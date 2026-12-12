/* This file is part of Kaiju, Copyright 2015,2016 Peter Menzel and Anders Krogh,
 * Kaiju is licensed under the GPLv3, see the file LICENSE. */


/* Since the definition of ex2 may differ between implementations,
   this header file MUST be included AFTER defining ex2
*/


#ifndef COMMONFMI_h
#define COMMONFMI_h

// const char ex1=16;   // Exponent for checkpoint index 1 (dist 2^e1 between them)
#define ex1 16   // Exponent for checkpoint index 1 (dist 2^e1 between them)


/* If ex2=3 the binary numbers are:
   size2 =   ...001000   (2^ex2=8)
   check2 =  ...000111 = (1<<ex2)-1
   round2 = ~...000111 = ...111000 (used to round -> set the lowest ex2 bits to zero)
*/
const IndexType size1 = (IndexType)1 << ex1;
//const IndexType check1 = size1-1;
const IndexType check1 = ((IndexType)1 << ex1)-1;
const IndexType size2 = (IndexType)1 << ex2;
// const IndexType check2 = size2-1;
const IndexType check2 = ((IndexType)1 << ex2)-1;
// const IndexType round2 = ~(size2-1);          /* 1 at every bit above bit ex2-1 */
const IndexType round2 = ~(((IndexType)1 << ex2)-1);          /* 1 at every bit above bit ex2-1 */



/*
  Find length to next index2 or end of BWT from position k.
*/
static inline int fmi_end_length(IndexType k, IndexType bwtlen) {
  IndexType k2 = k&round2;
  if ( k2+size2>bwtlen ) return bwtlen-k;
  else return k2+size2-k;
}



/* Where is the nearest chkpt2? Forward (+1) or backward (-1)
   If the bit ex2-1 is set, the number is half way or more from the previous
   checkpoint. So with mask = 1 << (ex2-1) the check is k&mask
*/
static inline int fmi_direction(IndexType k) {
  const IndexType mask = (IndexType)1 << (ex2-1);
  if ( k&mask ) return 1;
  else return -1;
}



/* Get the checkpointed FMI value for k and direction
   If direction=-1, the checkpoints are k>>ex2 and k>>ex1
   if          = 1, the checkpoints are chpt2=k>>ex2+1 and chpt1 = chpt2>>(ex1-ex2)
*/
static inline IndexType fmi_chpt_value_with_dir(const FMI *f, const IndexType k, const uchar c, const int direction) {
  IndexType chpt1, chpt2;

  chpt2 = k>>ex2;
  if (direction>0) chpt2 += 1;

  /* Note that if direction is +1 and we're just below a checkpoint1, then
     the checkpoint 1 to use is (k>>ex1)+1 rather than k>>ex1
     We can always use chpt1=chpt2>>(ex1-ex2)
  */
  chpt1 = chpt2>>(ex1-ex2);

  return f->index1[(size_t)chpt1 * (size_t)f->alen + c] +
         f->index2[(size_t)chpt2 * (size_t)f->alen + c];
}





/* Methods differ in allocation for index2
   + some additionals
*/
static FMI *alloc_FMI_common(uchar *bwt, IndexType bwtlen, int alen, size_t index2_size) {
  FMI *f = (FMI*)malloc(sizeof(FMI));
  f->alen = alen;
  f->bwt = bwt;
  f->bwtlen = bwtlen;
  f->N1 = ((bwtlen-1)>>ex1)+2;
  if (f->N1<<ex1 == bwtlen) f->N1 -= 1;
  f->N2 = ((bwtlen-1)>>ex2)+2;
  if (f->N1<<ex2 == bwtlen) f->N2 -= 1;
  f->index1 = (IndexType *)malloc((size_t)f->N1 * (size_t)alen * sizeof(IndexType));
  f->index2 = (ushort *)malloc((size_t)f->N2 * (size_t)alen * index2_size);
  return f;
}



/* This function sets the values at index1 and index2.
   Each FMI method may have to additionally recode the BWT
*/
static FMI *makeIndex_common(uchar *bwt, long bwtlen, int alen) {
  IndexType i, ii, R1, R2, *total;
  int a, *current;
  // uchar *sbwt;
  FMI *fmi = alloc_FMI(bwt,bwtlen,alen);

  current = (int *)calloc(alen,sizeof(int));
  total = (IndexType *)calloc(alen,sizeof(IndexType));
  for (a=0;a<alen;++a) fmi->index2[a]=0;

  /*
  for (a=0;a<alen;++a) fmi->index1[a]=0;
  for (a=0;a<alen;++a) current[a]=total[a]=0;
  */

  // Note that current char is NOT counted
  i=0;
  R1=R2=0;
  // sbwt=bwt;
  IndexType ten_percent = bwtlen/10;
  for (ii=0; ii<bwtlen; ++ii) {
    if ( (ii+1)%ten_percent==0 ) fprintf(stderr,"%d%% ... ",10*(int)((ii+1)/ten_percent));
    /* Check if we are at a checkpoint 1 */
    if ( !(ii&check1) ) {
      R1 = ii>>ex1;
      for (a=0;a<alen;++a) fmi->index1[(size_t)R1 * (size_t)alen + a]=total[a];
    }
    /* Check if we are at a checkpoint 2 */
    if ( ii>0 && !(ii&check2) ) {
      R2 = ii>>ex2;
      /* Checkpoint values */
      for (a=0; a<alen; ++a) fmi->index2[(size_t)R2 * (size_t)alen + a]=(ushort)(total[a]-fmi->index1[(size_t)R1 * (size_t)alen + a]);
      /* Reset counter */
      for (a=0;a<alen;++a) current[a]=0;
      i=0;
      // sbwt+=size2;
    }
    // a = sbwt[i];
    a = bwt[ii];
    if (a<0 || a>=alen) {
      fprintf(stderr,"makeIndex_common: letter %d not in range at %ld, alen=%d\n",a,ii,alen);
      exit(199);
    }
    total[a] += 1;
    current[a] += 1;
    // ++i;
  }

  // The last entry of index2 (doesn't matter if last was already a power of ex2)
  // R2 = 1+((ii-1)>>ex2);
  // R2 = 1+(ii>>ex2);
  R2 = fmi->N2-1;
  /* Insert values in checkpoint 2 */
  for (a=0;a<alen;++a) fmi->index2[(size_t)R2 * (size_t)alen + a]=(ushort)(total[a]-fmi->index1[(size_t)R1 * (size_t)alen + a]);

  fprintf(stderr,"index2 done ... ");

  // Save the letter starts in the last index1
  // Add to all of index1
  {
    size_t last_base = (size_t)(fmi->N1-1) * (size_t)alen;
    fmi->index1[last_base]=0;
    for (a=1;a<alen;++a) fmi->index1[last_base + a]=fmi->index1[last_base + a - 1]+total[a-1];
    for (R1=0; R1 < fmi->N1-1; ++R1) {
      size_t r1_base = (size_t)R1 * (size_t)alen;
      for (a=1;a<alen;++a) fmi->index1[r1_base + a] += fmi->index1[last_base + a];
    }
  }

  free(current);
  free(total);

  return fmi;
}


/* Write the FMI in file (binary) */
static void write_fmi_common(const FMI *f, int index2_size, FILE *fp) {
  fwrite(&(f->alen),sizeof(int),1,fp);
  fwrite(&(f->bwtlen),sizeof(IndexType),1,fp);
  fwrite(&(f->N1),sizeof(int),1,fp);
  fwrite(&(f->N2),sizeof(int),1,fp);
  fwrite(f->bwt,sizeof(uchar),(size_t)f->bwtlen,fp);
  fwrite(f->index1,sizeof(IndexType),(size_t)f->N1 * (size_t)f->alen,fp);
  fwrite(f->index2,(size_t)index2_size,(size_t)f->N2 * (size_t)f->alen,fp);
}



/* Read the FMI in file (binary)
*/
static FMI *read_fmi_common(int index2_size, FILE *fp) {
  FMI *f = (FMI *)malloc(sizeof(FMI));

  f->bwt=NULL;

  fread(&(f->alen),sizeof(int),1,fp);
  fread(&(f->bwtlen),sizeof(IndexType),1,fp);
  fread(&(f->N1),sizeof(int),1,fp);
  fread(&(f->N2),sizeof(int),1,fp);

  size_t bwt_bytes = (size_t)f->bwtlen * sizeof(uchar);
  f->bwt=(uchar *)malloc(bwt_bytes);
  fread(f->bwt,sizeof(uchar),(size_t)f->bwtlen,fp);

  size_t idx1_bytes = (size_t)f->N1 * (size_t)f->alen * sizeof(IndexType);
  f->index1 = (IndexType *)malloc(idx1_bytes);
  fread(f->index1,sizeof(IndexType),(size_t)f->N1 * (size_t)f->alen,fp);

  size_t idx2_bytes = (size_t)f->N2 * (size_t)f->alen * (size_t)index2_size;
  f->index2 = (ushort *)malloc(idx2_bytes);
  fread(f->index2,(size_t)index2_size,(size_t)f->N2 * (size_t)f->alen,fp);


  return f;
}



#endif
