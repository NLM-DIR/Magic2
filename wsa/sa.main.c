/*
 * sa.main.c : sortalign RNA aligner

 * Created April 18, 2025
 * Authors: Danielle Thierry-Mieg, Gean Thierry-Mieg, Greg Boratyn, NCBI/NLM/NIH

 * This code is public.

 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality

 * The algorithm extract words from the union of the targets and from the reads creating 2 long tables
 * Both tables are sorted
 *  sorting the targets is a preprocessing, so the time does not count
 *  sorting the reads is done datablock by datablock
 * The two sorted tables are 'merged' which is local in memory
 *  exporting a sequential table.
 * That table is sorted per read
 *  alignments are extended using the magicblast jumper algorithm
 * Finally auxiliary tables, like introns, or wiggles, are exported on demand

 * The code is heavilly parallelized using the channel paradigm borrowed from the Go language
 */

/*
  #define ARRAY_CHECK
  #define MALLOC_CHECK
*/
/* Examples: try   sortalign -h */


#include "sa.h"
#include "sa.hardware_info.h"

#ifdef __SSE2__
#define VECTORIZED_MEM_CPY
#include <emmintrin.h> // SSE2
#include <immintrin.h>
#endif /* __SSE2__ */

#ifdef USE_GPU
/* Minimal CUDA runtime declarations needed by plain C callers.
 * (including cuda_runtime.h directly in a .c file pulls in C++-only constructs)
 */
#include "sa.gpusort.h"
typedef int cudaError_t;
int  cudaSetDevice        (int device);
int  cudaGetDeviceCount   (int *count);
int  cudaHostRegister     (void *ptr, size_t size, unsigned int flags);
int  cudaHostUnregister   (void *ptr);

#define cudaHostRegisterDefault  0x00U
#endif

#ifdef USE_TORCH
#include "../wsa_torch/sa.torch.h"
#endif

  

static int NN = 1 ;
static  BOOL samStats = FALSE ;

static void showHitsDo (HIT *hit, long int iMax) ;
static BOOL saIsRunRepeated (const PP *pp, BB *bb) ;

/**************************************************************/
/************** utilities *************************************/
/**************************************************************/

static void showHits (BigArray hits)
{
  long int ii, iMax = hits ? bigArrayMax (hits) : 0 ;
  int n = NTARGETREPEATBITS ;
  int mask = (1 << n) - 1 ;
  for (ii = 0 ; ii < iMax && ii < 2700 ; ii++)
    {
      HIT *hit = bigArrp (hits, ii, HIT) ;
      printf (".. %ld:  r=%u\t%u\t%u\t%u\tmult %d %s\n"
	      , ii, hit->read, hit->chrom, hit->a1, hit->x1 >> (n+3), hit->x1 & mask
	      , (hit->x1 >> n) & 0x7 ? "intron" : ""
	      ) ;
    }
  printf ("......... max %ld\n", iMax) ;
} /* showHits */

/**************************************************************/

static void showHitsDo (HIT *hit, long int iMax)
{
  if (hit)
    for (long int ii = 0 ; ii < iMax && ii < 30 ; ii++, hit++)
      {
	printf (".. r=%u\t%u\t%u\t%u\n"
		, hit->read, hit->chrom, hit->a1, hit->x1
		) ;
      }
  printf (".........\n") ;
} /* showHitsDo */

/**************************************************************/

static void showAli (Array aligns)
{
  if (aligns)
    {
      long int ii, iMax = arrayMax (aligns) ;
      
      for (ii = 0 ; ii < iMax && ii < 100 ; ii++)
	{
	  ALIGN *ali = arrp (aligns, ii, ALIGN) ;
	  if (ali->score)
	    printf (".. chain %d\tchainScore %d\tchainErr %d chainAli %d\tscore %d\tr=%u : %d:%d/%d\tchr=%u : %d:%d/%d\tnErr %d\t %d::p %d n %d\tDA %d:%d\tMates %d:%d  a1-x1=%d\n"
		    , ali->chain, ali->chainScore
		    , ali->chainErr, ali->chainAli
		    , ali->score
		    , ali->read, ali->x0, ali->x1, ali->x2
		    , ali->chrom, ali->a0, ali->a1, ali->a2
		    , ali->nErr
		    , ali->id, ali->previous, ali->next
		    , ali->donor, ali->acceptor
		    , ali->mateA1, ali->mateA2
		    , ali->a1 - ali->x1
		    ) ;
	}
      printf (".........\n") ;
    }
  return ;
} /* showAli */

/**************************************************************/

static void showBigAli (BigArray aligns)
{
  if (aligns)
    {
      long int ii, iMax = bigArrayMax (aligns) ;
      
      for (ii = 0 ; ii < iMax && ii < 100 ; ii++)
	{
	  ALIGN *ali = bigArrp (aligns, ii, ALIGN) ;
	  if (ali->score)
	    printf (".. chain %d\tchainScore %d\tchainErr %d chainAli %d\tscore %d\tr=%u : %d:%d/%d\tchr=%u : %d:%d/%d\tnErr %d\t %d::p %d n %d\tDA %d:%d\tMates %d:%d  a1-x1=%d\n"
		    , ali->chain, ali->chainScore
		    , ali->chainErr, ali->chainAli
		    , ali->score
		    , ali->read, ali->x0, ali->x1, ali->x2
		    , ali->chrom, ali->a0, ali->a1, ali->a2
		    , ali->nErr
		    , ali->id, ali->previous, ali->next
		    , ali->donor, ali->acceptor
		    , ali->mateA1, ali->mateA2
		    , ali->a1 - ali->x1
		    ) ;
	}
      printf (".........\n") ;
    }
  return ;
} /* showBigAli */

/**************************************************************/
/**************************************************************/

/* pass a block to the aligners, but limit the number of blocks being processed */
static void loadRegulatorPut (const PP *pp, BB *bb, int *nnp, int *nMaxp, KEYSET isRunRepeated)
{
  int nn = ++(*nnp) ;
  /* long int get_current_rss_kb () ; */
  while  (nn > *nMaxp)
    {
      int nd = channelCount (pp->doneChan) ;
      *nMaxp = pp->nBlocks - nd ;
      if (nn <= *nMaxp)
	break ;
      usleep (1000000) ;  /* 1s, unit is microsecond */
    }
  if (bb->lane == -1)
    { /* check if we want to sort/merge the reads */
      keySet (isRunRepeated, bb->run) = saIsRunRepeated (pp, bb) ;
    }
  bb->isRunRepeated = keySet (isRunRepeated, bb->run) ;
  channelPut (pp->lcChan, bb, BB) ;
} /* loadRegulatorPut */

/**************************************************************/
/* The parameters of a run are fixed by its pilot block, see saRunParWait
 *   usually, this is the first block of the first file of the run, flagged in the parsers
 *   so the results do not depend on the relative speed of the parsers if a run has several files.
 * If other blocks of the same run come first, they are kept aside until the pilot is passed to the aligners,
 *   hence the pilot is always being aligned when another block waits for it, and a deadlock is impossible
 */
static void loadRegulator (const void *vp)
{
  BB bb = {0} ;
  const PP *pp = vp ;
  AC_HANDLE h = ac_new_handle () ;
  int nn = 0, nMax = pp->nBlocks ;
  KEYSET isRunRepeated = keySetHandleCreate (h) ;
  KEYSET hasPilot = keySetHandleCreate (h) ;
  Array aside = arrayHandleCreate (32, BB, h) ;
  int asideMax = pp->BMAX > 0 ? 1024/pp->BMAX : 1024 ; /* keep aside at most 1 Gigabyte of sequences */
  BOOL more = TRUE ;

  if (asideMax < 2)
    asideMax = 2 ;
  while (more || arrayMax (aside))
    {
      int run = 0 ;
      
      if (more)
	more = channelGet (pp->plChan, &bb, BB) ;
      if (more)
	{
	  run = bb.run ;
	  if (! bb.isPilot && ! keySet (hasPilot, run))
	    {
	      array (aside, arrayMax (aside), BB) = bb ;
	      if (arrayMax (aside) < asideMax)
		continue ;
	      run = 0 ;
	    }
	  else
	    {
	      if (keySet (hasPilot, run))
		bb.isPilot = FALSE ;  /* there is a single pilot per run */
	      keySet (hasPilot, run) = 1 ;
	      loadRegulatorPut (pp, &bb, &nn, &nMax, isRunRepeated) ;
	    }
	}
      if (! run && arrayMax (aside))
	{ /* the pilot is missing or very late, the oldest block kept aside becomes the pilot of its run */
	  BB *bb1 = arrp (aside, 0, BB) ;
	  run = bb1->run ;
	  bb1->isPilot = TRUE ;
	  keySet (hasPilot, run) = 1 ;
	}
      /* release all the blocks of this run */
      int jj = 0 ;
      for (int ii = 0 ; ii < arrayMax (aside) ; ii++)
	{
	  BB *bb1 = arrp (aside, ii, BB) ;
	  if (bb1->run == run)
	    loadRegulatorPut (pp, bb1, &nn, &nMax, isRunRepeated) ;
	  else
	    {
	      if (jj < ii)
		arr (aside, jj, BB) = *bb1 ;
	      jj++ ;
	    }
	}
      arrayMax (aside) = jj ;
    }
  channelClose (pp->lcChan) ; /* there is a single instance of the load regulator */
  ac_free (h) ;
  return ;
} /* load regulator */

/**************************************************************/
/**************************************************************/
/**************************************************************/

static void readParser (const void *vp)
{
  const PP *pp = vp ;
  RC rc ;
  
  while (channelGet (pp->fpChan, &rc, RC))
    {
#ifdef JUNK
      if (0)
	saSequenceParse (pp, &rc) ;
      else
#endif
	saParse (pp, &rc) ;
    }
  channelCloseSource  (pp->plChan) ;
  return ;
} /* Readparser */

/**************************************************************/

#ifdef JUNK
include <sys/resource.h>

void* f(void* arg) {
    struct rusage usage_start, usage_end;
    // Get resource usage at start
    getrusage(RUSAGE_THREAD, &usage_start);
    
    // Simulate memory-intensive work
    int size = 1000000;
    char* buffer = malloc(size);
    for (int i = 0; i < size; i += 4096) { // Touch pages
        buffer[i] = 1;
    }
    
    // Get resource usage at end
    getrusage(RUSAGE_THREAD, &usage_end);
    
    // Calculate page faults
    long minor_faults = usage_end.ru_minflt - usage_start.ru_minflt;
    long major_faults = usage_end.ru_majflt - usage_start.ru_majflt;
    
    printf("Thread %ld: Minor faults: %ld, Major faults: %ld\n", 
           (long)arg, minor_faults, major_faults);
    free(buffer);
    return NULL;
}
#endif

/**************************************************************/
/**************************************************************/
/* join the readSeeds and the targetSeeds to create the matchedSeeds
 * this code is duplicated on the GPU
 */

static long int  matchSeedsDo (const PP *pp, const BB *bbG, BB *bb,   BigArray cwsG, BigArray cwsR)
{
  BigArray sms = bb->sms ;
  long int nSm = bigArrayMax (sms) ;
  
  long int i = 0, iMax = bigArrayMax (cwsG) ;
  long int j = 0, jMax = bigArrayMax (cwsR) ;

  
  if (!iMax || !jMax)
    return 0 ;
  
  unsigned int mask = step1 - 1 ;
  const CW *restrict cw = bigArrp(cwsG, 0, CW) ;
  const CW *restrict rw = bigArrp(cwsR, 0, CW) ;
  const CW *restrict cw1;
  const CW *restrict cwMax = cw + iMax ;
  
  while  (i < iMax && j < jMax)
    {
      if ((i & mask) == 0)
	{
	  if (rw->seed <= (unsigned int) cw->seed)
	    {
	      cw++ ;
	      i++ ;
	      bb->skips0++;
	      continue;
	    }
	  else if (rw->seed <= (unsigned int) cw->pos)
	    {
	      cw += step1 ;
	      i += step1 ;
	      bb->skips1++;
	      continue;
	    }
	  else if (rw->seed <= (unsigned int) cw->nam)
	    {
	      cw += step2 ;
	      i += step2 ;
	      bb->skips2++;
	      continue;
	    }
	  else if (rw->seed <= (unsigned int) cw->intron)
	    {
	      cw += step3 ;
	      i += step3 ;
	      bb->skips3++;
	      continue;
	    }
	  else
	    {
	      cw += step4 ;
	      i += step4 ;
	      bb->skips4++;
	      continue;
	    }
	}
      if (cw->seed < rw->seed)
	/* { int di = ((i & 0xf) == 0 && (cw+16)->seed < rw->seed ? 16 : 1) ; i += di ; cw += di ; bb->skipsNotFound++ ;  } */
	{ i++; cw++; bb->skipsNotFound++ ; } 
      else if (cw->seed > rw->seed)
	/* { int dj = ((j & 0xf) == 0 && (rw+16)->seed < cw->seed ? 16 : 1) ; j += dj ; rw += dj ; } */
	{ j++ ; rw++ ; }
      else
	{
	  long int i1 = i ;
	  bb->skipsFound++ ;
	  
	  for (cw1 = cw ; cw1 < cwMax ; i1++, cw1++)
	    {
	      if ((i1 & mask) == 0)
		continue ;
	      if (cw1->seed != rw->seed)
		break ;
	      /* create a match record */
	      SEEDMATCH *smp = bigArrayp (sms, nSm++, SEEDMATCH) ;
#ifdef VECTORIZED_MEM_CPY
	      
	      __m128i u = _mm_load_si128((__m128i*)rw) ;
	      __m128i v = _mm_load_si128((__m128i*)cw1) ;
	      
	      __m128i mask = _mm_set_epi32(~0, ~0, ~0, 0) ;
	      
	      _mm_store_si128((__m128i*)smp,   _mm_and_si128(u, mask)) ;
	      _mm_store_si128((__m128i*)smp+1, _mm_and_si128(v, mask)) ;  
	      
#else		  
	      smp->readSeed = smp->targetSeed = 0 ;
	      
	      smp->read = rw->nam ;
	      smp->x1 = rw->pos ;
	      smp->readFlags = rw->intron ;
	      
	      smp->target = cw1->nam ;
	      smp->a1 = cw1->pos ;
	      smp->targetFlags = cw1->intron ;
#endif
	    }
	  j++ ; rw++ ;
	}
    }
  return nSm ;
}  /* matchSeedsDo */

/**************************************************************/

static long int  matchSeeds (const PP *pp, const BB *bbG, BB *bb)
{
  long int nSm = 0 ;

  bb->sms = bigArrayHandleCreate(pp->BMAX * (1 << 20)/pp->tStep, SEEDMATCH, bb->h) ;
  for (int kk = 0; kk < NN ; kk++)
    {
      BigArray cwsG =bbG->cwsN[kk] ;
      BigArray cwsR =bb->cwsN[kk] ;
      nSm += matchSeedsDo (pp, bbG, bb, cwsG, cwsR) ;
      bigArrayDestroy (bb->cwsN[kk]) ; bb->cwsN[kk] = 0 ; /* the read seeds are no longer needed */
    }
  if (bb->cwsShort && bbG->cwsShort)
    {  /* short-read library, additional search on the short targets */
      nSm += matchSeedsDo (pp, bbG, bb, bbG->cwsShort, bb->cwsShort) ;
      bigArrayDestroy (bb->cwsShort) ; bb->cwsShort = 0 ; /* the read seeds are no longer needed */
    }
  return nSm ;
}  /* matchSeeds */

/**************************************************************/

long int saGetPairHits (const PP *pp, BB *bb, long int kk0)
{
  BOOL debug = FALSE ;
  BOOL useIntronSeeds = ! pp->ignoreIntronSeeds ;
  BigArray hits = 0 ;
  BigArray intronHits = 0 ;
  long int nn = 0, k = 0, kk = 0 ;
  unsigned int targetMax = (dictMax (pp->bbG.dict) << CW_SHIFT) | CW_SHORT | CW_STRAND ;  /* include the bits of the last target */
  int chromA = 0, chromLength = 0 ;
  const long unsigned int mask26 = (1L << 26) - 1 ;
  const int intronBonus = 1 ;
  int nTooManyRepeats = 0 ;
  int nBadTarget = 0 ;
  int absoluteMax = 0x1 << NTARGETREPEATBITS ;
  int absoluteX1Max = 0x1 << ( 31 - 3 - NTARGETREPEATBITS) ; /* 8 Mb, x1 is shifted by 3 + NTARGETREPEATBITS and must remain positive */
  int maxTargetRepeats = pp->maxTargetRepeats  ;
  long int nIntronHits = 0 ;
  long int kMax = bigArrayMax (bb->sms) ;
#ifdef USE_TORCH
  TORCHMATCH *smp = bigArrp (bb->sms, kk0, TORCHMATCH) ;
#else
  SEEDMATCH *smp = bigArrp (bb->sms, kk0, SEEDMATCH) ;
#endif
  unsigned int pair = smp->read >> (CW_SHIFT + 1) ; /* one more bit: read1/read2 */

  hits = bb->hits =  bigArrayReCreate(bb->hits, 256, HIT);
  intronHits = bb->intronHits = bigArrayReCreate (bb->intronHits, 128, INTRONHIT) ;
  
  for (kk = kk0 ; kk < kMax && (smp->read >> (CW_SHIFT + 1)) == pair ; kk++, smp++)
    {
      long int a1, x1 ;
      HIT *hit = 0 ;

      if (!smp->target || smp->target > targetMax)
	{ nBadTarget++ ; continue ; }
      const BOOL isShortSeed = smp->read & CW_SHORT ;  /* found in the index of the short targets */
      const int seedLength = isShortSeed ? SHORTSEEDLENGTH : pp->seedLength ;
      if (smp->x1 + seedLength >= absoluteX1Max)
	messcrash ("read coordinate x1=%d too large, the maximal length of a read is %d bases", (int)smp->x1, absoluteX1Max) ;
      /* success, non intron case */
      if (((smp->targetFlags >> 31) & 0x1) == 0x0)
	{
	  BOOL readUp = smp->read & 0x1 ;
	  BOOL chromUp = smp->target & 0x1 ;
	  int nTargetRepeats = smp->targetFlags ;
	  
	  if (1 && nTargetRepeats > maxTargetRepeats)
	    {  nTooManyRepeats++ ; continue ; }
	  /* The weight of a hit decreases with its number of repeats, see saAlignDo
	   * The short seeds are taken at every position and carry less information
	   * so they receive the minimal weight, otherwise the short targets would mask
	   * a longer alignment on the genome
	   */
	  if (isShortSeed && nTargetRepeats < 5)
	    nTargetRepeats = 5 ;
	  /* report at most absoluteMax (i.e. 31) */
	  if (nTargetRepeats >= absoluteMax)
	    nTargetRepeats = absoluteMax - 1 ; 
	  if (0 && useIntronSeeds) continue ;
	  nn++ ;
	  hit = bigArrayp (hits, k++, HIT) ;
	  hit->read = smp->read >> 2 ;
	  a1 = smp->a1 ;
	  x1 = smp->x1 ;
	  chromUp ^= readUp ; /* we want to be on strand plus of the read */
	  readUp = 0 ;
	  if (! chromUp)  /* readUp agrees with chromUp, plus strand of the genome */
	    {
	      hit->a1 =
		a1            /* position of the first base of the seed */
		- x1          /* locate the virtual position of base 0 of the read */
		+ 1 ;         /* avoid zero */
	      hit->x1 = x1 << 3 ;  /* reserve 3 bits for the intron seeds */
	      hit->chrom = smp->target & (~0x1) ; /* zero the strand bit */
	      hit->x1 = ( hit->x1 << NTARGETREPEATBITS) | nTargetRepeats ;  /* store inside x1 */
	    }
	  else    /* minus strand of the genome */
	    {
	      hit->chrom = smp->target | 0x1 ; /* set the strand bit */
	      hit->a1 =
		a1            /* position of the first base of the seed */
		+ (seedLength - 1)  /* go the last base of the seed */
		+ x1   /* locate the virtual position of base 0 of the read */
		+ 1 ;  /* avoid zero */
	      hit->x1 = x1 << 3 ;  /* reserve 3 bits for the intron seeds */
	      hit->x1 = ( hit->x1 << NTARGETREPEATBITS) | nTargetRepeats ;  /* all intron seeds are valuable */			
	    }
	}
      else  if (useIntronSeeds)  /* INTRON */
	{
	  BOOL readUp = smp->read & 0x1 ;
	  BOOL chromUp = smp->target & 0x1 ; 
	  INTRONHIT *intronHit = 0 ;
	  unsigned int z = smp->targetFlags ;
	  unsigned int isIntronDown = (z >> 28) & 0x4 ;
	  int da1 =  z & 0xf ; /* nb of letters in first exon : 4....11 */
	  int da  =  ((z >> 4) & mask26) ;  /* intron length < 32Mb */
	  
	  chromUp ^= readUp ; /* we want to be on strand plus of the read */
	  readUp = 0 ;
	  hit = 0 ;
	  
	  if (! chromUp)  /* readUp agrees with chromUp, plus strand of the genome */
	    {
	      a1 = smp->a1 ;       /* first base of intron in the genome, in bio coordinates */
	      x1 = smp->x1 + da1 ;  /* matching base on the read */
	      
	      /* Create a hit to the last two bases of the donor exon (x1-2 / a1-2) */
	      nn++ ;
	      hit = bigArrayp (hits, k++, HIT) ;
	      hit->read = smp->read >> 2 ;
	      hit->chrom = smp->target & (~0x1) ; /* zero the strand bit */
	      if (0 && isIntronDown == 0) hit->chrom |= 0x1 ; /* to cluster on the correct strand of the chroms */
	      hit->x1 =
		((x1 - 2) << 3)   /* reserve 3 bits for the intron seeds */
		| isIntronDown    /* bit 3 gives the intron strand */
		| 0x1             /* donor site */
		;
	      hit->a1 =
		(a1 - 2)            /* position of the first base of the seed */
		- (x1 - 2)          /* locate the virtual position of base 0 of the read */
		- intronBonus       /* prefer intron match to exon match */
		+ 1 ;               /* avoid zero */
	      hit->x1 = ( hit->x1 << NTARGETREPEATBITS) | 0x1 ;  /* all intron seeds are valuable */
	      hit->chrom ^= (hit->read & 0x1) ; /* flip chrom for the second read of a pair, the second hit is flipped below */

	      /* Create a hit to the first two bases of the acceptor exon (x1/ a1 + da) */
	      nn++ ;
	      hit = bigArrayp (hits, k++, HIT) ;
	      hit->read = smp->read >> 2 ;
	      hit->chrom = smp->target & (~0x1) ; /* zero the strand bit */
	      if (0 && isIntronDown == 0) hit->chrom |= 0x1 ; /* to cluster on the correct strand of the chroms */
	      hit->x1 =
		((x1) << 3)   /* reserve 3 bits for the intron seeds */
		| isIntronDown    /* bit 3 gives the intron strand */
		| 0x2             /* acceptor site */
		;
	      hit->a1 =
		(a1 + da)            /* position of the first base of the seed */
		- (x1)          /* locate the virtual position of base 0 of the read */
		- intronBonus       /* prefer intron match to exon match */
		+ 1 ;               /* avoid zero */
	      hit->x1 = ( hit->x1 << NTARGETREPEATBITS) | 0x1 ;  /* all intron seeds are valuable */

	      intronHit = bigArrayp (intronHits, nIntronHits++, INTRONHIT) ;
	      intronHit->chrom = (smp->target >> CW_SHIFT) << 1 ; /* same coding as ALIGN->chrom, zero the strand bit */
	      intronHit->read = smp->read >> 2 ;
	      intronHit->a1 = a1 - 1 ;  /* last base of first exon */
	      intronHit->a2 = a1 + da ; /* first base of second exon */
	      intronHit->x1 = x1 - 1 ;  /* last base of first exon */
	      intronHit->x2 = x1 ;      /* first base of second exon */
	    }	  
	  else  /* plus strand on the read and minus strand  on the genome */
	    {
	      a1 = smp->a1 ;       /* first base of intron in the genome, in bio coordinates */
	      x1 = smp->x1 + (seedLength - da1) - 1 ;  /* matching base on the read */
	      
	      intronHit = bigArrayp (intronHits, nIntronHits++, INTRONHIT) ;
	      intronHit->chrom = ((smp->target >> CW_SHIFT) << 1) | 0x1 ; /* same coding as ALIGN->chrom, set the strand bit */
	      intronHit->x1 = x1 ;
	      intronHit->x2 = x1 + 1 ;
	      intronHit->a2 = a1 - 1 ; /* first base of intron */
	      intronHit->a1 = a1 + da ; /* last base of intron */

	      if (intronHit->chrom != chromA)
		{
		  chromA = intronHit->chrom ;
		  Array dnaG = arr (pp->bbG.dnas, chromA >> 1, Array) ;
		  chromLength = arrayMax (dnaG) ;
		}
	      if (1)
		{
		  intronHit->a1 = chromLength - intronHit->a1 + 1 ;
		  intronHit->a2 = chromLength - intronHit->a2 + 1 ;
		}

	      /* Create a hit to the first two bases of the acceptor exon (x1+1,x1+2 / a1-1,a1-2) */
	      nn++ ;
	      hit = bigArrayp (hits, k++, HIT) ;
	      hit->read = smp->read >> 2 ;
	      hit->chrom = smp->target | 0x1 ; /* set the strand bit */
	      if (0 && isIntronDown == 0) hit->chrom ^= 0x1 ; /* to cluster on the correct strand of the chroms */
	      hit->x1 =
		((x1 + 1) << 3)   /* reserve 3 bits for the intron seeds */
		| isIntronDown    /* bit 3 gives the intron strand */
		| 0x2             /* acceptor site */
		;
	      hit->a1 =
		(a1 - 1)       /* position of the first base of the seed */
		+ (x1 + 1)          /* locate the virtual position of base 0 of the read */
		- intronBonus       /* prefer intron match to exon match */
		+ 1 ;               /* avoid zero */
	      hit->x1 = ( hit->x1 << NTARGETREPEATBITS) | 0x1 ;  /* all intron seeds are valuable */
	      hit->chrom ^= (hit->read & 0x1) ; /* flip chrom for the second read of a pair, the second hit is flipped below */

	      /* Create a hit to the last two bases of the donor exon (x1-1,x1/ a1 + da+1,a1+da) */
	      nn++ ;
	      hit = bigArrayp (hits, k++, HIT) ;
	      hit->read = smp->read >> 2 ;
	      hit->chrom = smp->target | 0x1 ; /* set the strand bit */
	      if (0 && isIntronDown == 0) hit->chrom ^= 0x1 ; /* to cluster on the correct strand of the chroms */
	      hit->x1 =
		((x1 - 1) << 3)   /* reserve 3 bits for the intron seeds */
		| isIntronDown    /* bit 3 gives the intron strand */
		| 0x1             /* donor site */
		;
	      hit->a1 =
		(a1 + da + 1)            /* position of the first base of the seed */
		+ (x1 - 1)          /* locate the virtual position of base 0 of the read */
		- intronBonus       /* prefer intron match to exon match */
		+ 1 ;               /* avoid zero */
	      hit->x1 = ( hit->x1 << NTARGETREPEATBITS) | 0x1 ;  /* all intron seeds are valuable */
	    }
	}
      else
	continue ;
      
      if (hit)
	hit->chrom ^= (hit->read & 0x1) ; /* flip chrom for the second read of a pair */
    }

  if (k)
    saSort (bb->hits, 3) ;
  if (debug)
    fprintf (stderr, "..MatchSeedsDo found %ld matches for pair %u\n", k, pair) ;

  return kk - kk0 ; /* number of records consumed */
}  /* saGetPairHits */

/**************************************************************/
/**************************************************************/
#ifdef JUNK
static void sortHitsFuse (const PP *pp, BB *bb)
{
  BigArray aa = bb->hits ;
  long int iMax = aa ? bigArrayMax (aa) : 0 ;
  char tBuf[25] ;
  
  if (pp->debug) printf ("+++ %s: Start sortHitsFuse merging %ld arrays\n", timeBufShowNow (tBuf), iMax) ;


  if (iMax == 0)
    bb->hits = 0 ;
  else if (iMax == 1)
    bb->hits = bigArray (aa, 0, BigArray) ;
  else
    {
      BigArray a ;
      long int n = 0 ;
      HIT *up ;
      for (long int i = 0 ; i < iMax ; i++)
	{
	  a = bigArray (aa, i, BigArray) ;
	  n += bigArrayMax (a) ;
	}
      bb->hits = bigArrayHandleCreate (n, HIT, bb->h) ;
      up = bigArrayp (bb->hits, n - 1, HIT) ; /* make room */
      up = bigArrayp (bb->hits, 0, HIT) ;
      for (int i = 0 ; i < iMax ; i++)
	{
	  a = bigArray (aa, i, BigArray) ;
	  n = bigArrayMax (a) ;
	  if (n > 0)
	    {
	      memcpy (up, bigArrp (a, 0, HIT), n * sizeof (HIT)) ;
	      up += n ;
	    }
	  bigArrayDestroy (a) ;
	}
      bigArrayDestroy (aa) ;
    }
  return ;
} /* sortHitsFuse */
#endif
/**************************************************************/
/**************************************************************/
#include <stdint.h>

/**************************************************************/

static void runErrorsCumulate (int run, Array runErrors, Array bb)
{
  Array aa = array (runErrors, run, Array) ;
  int iMax = arrayMax (bb) ;
  if (aa && iMax)
    for (int i = 0 ; i < iMax ; i++)
      array (aa, i, int) += array (bb, i, int) ;
} /* runErrorsCumulate */

/**************************************************************/

static void reportRunErrors (const PP *pp, int run, Array runStats, Array runErrors)
{
  const char *rNam = dictName (pp->runDict, run) ;
  AC_HANDLE h = ac_new_handle () ;
  char *fNam = hprintf (h, "%s%s.errorProfile.tsf"
			, pp->outFileName
			, rNam
			) ;
  ACEOUT ao = aceOutCreate (fNam, 0, 0,  h) ;
  int type ;

  if (run)
    {
      char buf[8] ;
      const char *AGCT = "AGCT" ;
      const char *rNam = dictName (pp->runDict, run) ;      
      RunSTAT *rs = arrayp (runStats, run, RunSTAT) ;
      Array errors = array (runErrors, run, Array) ;

      aceOutDate (ao, "##", "Mismatches") ;
      aceOutf (ao, "%s\tAny\ti\t%d\n"
	       , rNam, rs->nErr
	       ) ;

      /* substitutions */
      for (int longBase = 0 ; longBase < 4 ; longBase++)
	{
	  buf[0] = AGCT[longBase] ;
	  buf[1] = '>' ;
	  for (int shortBase = 0 ; shortBase < 4 ; shortBase++)
	    {
	      type = (longBase << 2) | shortBase ;
	      buf[2] = AGCT[shortBase] ;
	      buf[3] = 0 ;

	      aceOutf (ao, "%s\t%s\ti\t%d\n"
		       , rNam, buf, array (errors, type, int)
		       ) ;
	    }
	}
      /* insertions */
      memcpy (buf, "Ins", 3) ;
      for (int shortBase = 0 ; shortBase < 4 ; shortBase++)
	{
	  type = 0x10 + shortBase ;
	  buf[3] = AGCT[shortBase] ;
	  buf[4] = 0 ;
	  aceOutf (ao, "%s\t%s\ti\t%d\n"
		   , rNam, buf, array (errors, type, int)
		   ) ;
	}
      /* deletions */
      memcpy (buf, "Del", 3) ;
      for (int longBase = 0 ; longBase < 4 ; longBase++)
	{
	  type = 0x20  | (longBase << 2) ;
	  buf[3] = AGCT[longBase] ;
	  buf[4] = 0 ;
	  aceOutf (ao, "%s\t%s\ti\t%d\n"
		   , rNam, buf, array (errors, type, int)
		   ) ;
	}
    }
  ac_free (h) ;
} /* runErrorsCumulate */

/**************************************************************/
/********************************************************************/
/********************************************************************/

static void sortAlignTableCaption (const PP *pp, ACEOUT ao)
{
  char tBuf[25] ;
  aceOutf (ao, "## %s Magic aligner\n", timeBufShowNow(tBuf)) ;
  if (1)
    aceOutf (ao, "## Author: Danielle et Jean Thierry-Mieg, Greg Boratyn, NCBI, mieg@ncbi.nlm.nih.gov\n") ;
  if (0)
    aceOutf (ao, "## Latest version and documentation are  available from https://www.ncbi.nlm.nih.gov/IEB/Research/Acembly/Software\n") ;
  aceOutf (ao, "## Sequences are 1-based\n") ;
  if(0)
    {
      aceOutf (ao, "## 5\'All DNA sequences are read on the strand going away from the edges of the alignment\n") ;
      aceOutf (ao, "## So for donors and acceptors the match part (identical on read and target) and the overhang part are read on the opposite strands,\n"
	       "## The advantage of this unusual convention is that the beginning of all these words is independent of the length of the read, \n"
	       "## independent of the strand of the read or of the target, and the overhang at the donor site is identical to the \n"
	       "## match at the acceptor site and vice versa, so the donor acceptor pairs are easy to recognize.\n"
	       ) ;
    }
  aceOutf (ao, "##Read\tAlignment score\tRead multiplicity") ;
  aceOutf (ao, "\tRead length to be aligned, i.e. removing eventual adaptors, leading Ts or trailing As not matching the target") ;
  aceOutf (ao, "\tRead length aligned") ;
  aceOutf (ao, "\tfrom base") ;
  aceOutf (ao, "\tto base, coordinates of the alignment in the read") ;
  
  
  aceOutf (ao, "\tTarget_class (A_mito ... Z_genome) defines a Bayesian hierarchy of most desirable targets, used by some of the post-processing steps. Theses names are prioritized alphabetically") ;
  aceOutf (ao, "\tGene, as given in the target fasta file as : >target_name|Gene|gene_name, to avoid confusions, RefSeq gene names are prefixed by X__") ;
  aceOutf (ao, "\tUniqueness, number of genes or genomic sites on which the read aligns at best score, if the strand of the best alignements varies, the number is negative, hence -2 likely indicates a single alignment on 2 genes antisense to each other") ;
  aceOutf (ao, "\tTarget, the identifier given in the -t fasta file, for example a chromosome or a trancscritpt") ;
  
  aceOutf (ao, "\tfrom base") ;
  aceOutf (ao, "\tto base, coordinates of the alignment in the target") ;
  
  /*
    if (pp->solid)
    aceOutf (ao, "\tNumber of SOLiD corrected bases") ;
    else
  */
  aceOutf (ao, "\tNumber of N bases") ;
  aceOutf (ao, "\tNumber of mismatches") ;
  
  
  
  aceOutf (ao, "\tMissmatches: read position:type,... single base variation  (base in target > base in read); single base insertion (+ base inserted in read); single base deletion (- target base missing from read), given in the coordinates and the orientation of the read") ;
  aceOutf (ao, "\tMissmatches: target position:type,... single base variation  (base in target > base in read); single base insertion (+ base inserted in read); single base deletion (- target base missing from read), given in the coordinates and the orientation of the target") ;
  
  aceOutf (ao, "\tTarget prefix, reserved, exported as -\tTarget suffix, reserved, exported as -") ;
  aceOutf (ao, "\t5' overhang read backwards, i.e complementary to the unaligned 5' part of the read, max %d bp", pp->OVLN) ;
  aceOutf (ao, "\t3' overhang read forward, i.e. identical to the unaligned 3' part of the read, max %d bp", pp->OVLN) ;
  
  aceOutf (ao, "\tChain, all lines of a read with the same chain number belong to the same alignment\tChain score, sum of the scores of the exons, including the class bonus") ;
  aceOutf (ao, "\n") ;
  
  aceOutf (ao, "#Run/Read\tScore\tRead multiplicity\tLength to align\tAligned length\tfrom base\tto base in read") ;
  aceOutf (ao, "\tTarget class\tGene (X__name for RefSeq)\tTarget multiplicity\tTarget name (_name for RefSeq)\tfrom base\tto base on target") ;
  
  aceOutf (ao, "\tNumber of %s bases\tNumber of mismatches\tPosition:type in read\tPosition:type in target\tTarget prefix\tTarget suffix\t5'overhang (reverse-complemented)\t3'Overhang\tChain\tChain score", pp->solid ? "corrected" : "N") ;
  
  aceOutf (ao, "\n") ;
} /* sortAlignTableCaption */

/**************************************************************/

static void exportDoNoGz (const PP *pp, BB *bb)
{
  ALIGN *ap = bigArrp (bb->aligns, 0, ALIGN) ;
  long int ii, aMax = bigArrayMax (bb->aligns) ;
  DICT *dict = bb->dict ;
  DICT *errDict = bb->errDict ;
  DICT *dictG = pp->bbG.dict ;
  BOOL pairedEnd = bb->runStat.p.nPairs > 0 ;
  const char *run = dictName (pp->runDict, bb->run) ;
  AC_HANDLE h = ac_new_handle () ;
  char *runNam = hprintf (h, "hits/%s.%d.hits", run, bb->lane) ;
  ACEOUT ao = aceOutCreate (pp->outFileName, runNam, pp->gzo, h) ;
  aceOutDate (ao, "###", "sortaling hits") ;
  sortAlignTableCaption (pp, ao) ;

  for (ii = 0 ; ii < aMax ; ii++, ap++)
    {
      int read = ap->read ;
      int chrom = ap->chrom ;
      int x1 = ap->x1 ;
      int x2 = ap->x2 ;
      int a1 = ap->a1 ;
      int a2 = ap->a2 ;
      int nerr = ap->nErr ;
      int nN = ap->nN ;
      int mult = bb->multiplicity ? arr (bb->multiplicity, read, int) : 1 ;
      if (read)
	{
	  /* if the identical reads were merged, the names are of the form zz.<lane>.<number>#<multiplicity>, see saCodeSequenceSeeds */
	  aceOutf (ao, "%s/%s%s", run, dictName (dict, read >> 1), (pairedEnd ? ((read & 0x1 )? "<" : ">") : "")) ; 
	  aceOutf (ao, "\t%d", ap->chainScore) ;
	  aceOutf (ao, "\t%d", mult) ; 
	  aceOutf (ao, "\t%d", ap->rightClip - ap->leftClip) ;
	  aceOutf (ao, "\t%d\t%d\t%d", ap->chainAli, x1, x2) ;
	  aceOutf (ao, "\t%c\t-", ap->targetClass) ;
	  aceOutf (ao, "\t%d", ap->nChains) ; /* ap->targetMultiplicity */
	  aceOutf (ao, "\t%s", dictName (dictG, chrom >> 1)) ;
	  aceOutf (ao, "\t%d\t%d", a1, a2) ;
	  aceOutf (ao, "\t%d\t%d", nN, nerr) ;
	  aceOutf (ao, "\t%s", ap->errShort ? dictName (errDict, ap->errShort) : "-") ;
	  aceOutf (ao, "\t%s", ap->errLong ? dictName (errDict, ap->errLong) : "-") ;
	  aceOut  (ao, "\t-\t-") ;  /* prefix suffix in genome */
	  aceOutf (ao, "\t%s", ap->leftOverhang ? dictName (dict, ap->leftOverhang) : "-") ;
	  aceOutf (ao, "\t%s", ap->rightOverhang ? dictName (dict, ap->rightOverhang) : "-") ;
	  aceOutf (ao, "\tchain %d 1", ap->chain) ;
	  aceOutf (ao, "\t%d", ap->chainScore) ;
	  aceOut  (ao, "\n") ;
	}
    }

  ac_free (h) ;
  return ;
} /* exportDoNoGz */

/**************************************************************/

static void exportDoGz (const PP *pp, BB *bb)
{
  ALIGN *ap = bigArrp (bb->aligns, 0, ALIGN) ;
  long int ii, aMax = bigArrayMax (bb->aligns) ;
  DICT *dict = bb->dict ;
  DICT *errDict = bb->errDict ;
  DICT *dictG = pp->bbG.dict ;
  BOOL pairedEnd = bb->runStat.p.nPairs > 0 ;
  const char *run = dictName (pp->runDict, bb->run) ;
  AC_HANDLE h = ac_new_handle () ;
  char *runNam = hprintf (h, "hits/%s.%d.hits", run, bb->lane) ;
  int size = 1 << 23 ; /* 8 mega */
  Stack s = stackHandleCreate (1 << 23, h) ;
  char *fNam = hprintf (h, "%s%s.gz", pp->outFileName, runNam) ;
  gzFile gzf = gzf = gzopen (fNam, "wb") ;
  ACEOUT ao = aceOutCreateToStack (s,h) ; 

  aceOutDate (ao, "###", "sortaling hits") ;
  sortAlignTableCaption (pp, ao) ;
  char *cp = stackText (s, 0) ;
  int k = strlen (cp) ;
  gzwrite (gzf, cp, k) ;
  stackClear (s) ;

  int guard = size - (0x1 << 18) ; // 100k 
  for (ii = 0 ; ii < aMax ; ii++, ap++)
    {
      int read = ap->read ;
      int chrom = ap->chrom ;
      int x1 = ap->x1 ;
      int x2 = ap->x2 ;
      int a1 = ap->a1 ;
      int a2 = ap->a2 ;
      int nerr = ap->nErr ;
      int nN = ap->nN ;

      if (read)
	{
	  aceOutf (ao, "%s/%s%s", run, dictName (dict, read >> 1), (pairedEnd ? ((read & 0x1 )? "<" : ">") : "")) ; 
	  aceOutf (ao, "\t%d", ap->chainScore) ;
	  aceOutf (ao, "\t%d", 1) ; /* ap->multiplicity */
	  aceOutf (ao, "\t%d", ap->rightClip - ap->leftClip) ;
	  aceOutf (ao, "\t%d\t%d\t%d", ap->chainAli, x1, x2) ;
	  
	  aceOutf (ao, "\t%c\t-", ap->targetClass) ;
	  aceOutf (ao, "\t%d", ap->nChains) ; /* ap->targetMultiplicity */
	  aceOutf (ao, "\t%s", dictName (dictG, chrom >> 1)) ; 
	  aceOutf (ao, "\t%d\t%d", a1, a2) ;
	  aceOutf (ao, "\t%d\t%d", nN, nerr) ;
	  aceOutf (ao, "\t%s", ap->errShort ? dictName (errDict, ap->errShort) : "-") ;
	  aceOutf (ao, "\t%s", ap->errLong ? dictName (errDict, ap->errLong) : "-") ;
	  aceOut (ao, "\t-\t-") ;  /* prefix suffix in genome */
	  aceOutf (ao, "\t%s", ap->leftOverhang ? dictName (dict, ap->leftOverhang) : "-") ;
	  aceOutf (ao, "\t%s", ap->rightOverhang ? dictName (dict, ap->rightOverhang) : "-") ;
	  aceOutf (ao, "\tchain %d 1", ap->chain) ;
	  aceOutf (ao, "\t%d", ap->chainScore) ;
	  aceOut (ao, "\n") ;
	}
      if (stackPos (s) > guard)
	{
	  cp = stackText (s, 0) ;
	  k = stackPos (s) ;
	  gzwrite (gzf, cp, k) ;
	  stackClear (s) ;
	}
    }

  if (stackPos (s))
    {
      cp = stackText (s, 0) ;
      k = stackPos (s) ;
      gzwrite (gzf, cp, k) ;
      stackClear (s) ;
    }

  if (gzclose(gzf) != Z_OK)
    messcrash("gzclose failed");   /* important: the trailer/flush happens here */

  ac_free (h) ;
  return ;
} /* exportDoGz */

/**************************************************************/

static void exportDo (const PP *pp, BB *bb)
{
  if (0 && pp->gzo)  // not faster and more risky
    exportDoGz (pp, bb) ;
  else
    exportDoNoGz (pp, bb) ;
  return ;
} /* exportDo */
  
/**************************************************************/
/**************************************************************/

static void export (const void *vp)
{
  BB bb = {0} ;
  const PP *pp = vp ;
  clock_t  t1, t2, dt = 50 * CLOCKS_PER_SEC ;
  
  char tBuf[25] ;
  int n, nn = 0 ;
  float nG = 0 ;

  int runMax = dictMax (pp->runDict) ;
  ACEOUT aos[runMax + 1]  ;
  ACEOUT aoes[runMax + 1]  ;
  ACEOUT aots[runMax + 1]  ;
  AC_HANDLE h = ac_new_handle () ;
  
  
  memset (aos, 0, sizeof (aos)) ;
  memset (aoes, 0, sizeof (aoes)) ;
  memset (aots, 0, sizeof (aots)) ;

  if (pp->tabular)
    for (int run = 1 ; run <= runMax ; run++)
      aots[run] = saTabularCreateFile (pp, run, h) ;

  if (pp->sam || pp->bam)
    {
      for (int run = 1 ; run <= runMax ; run++)
	{
	  bb.run = run ;
	  aos[bb.run] = saSamCreateFile (pp, &bb, FALSE, pp->bamHandle) ;
	  aoes[bb.run] = saSamCreateFile (pp, &bb, TRUE, pp->bamHandle) ;
	}
    }
  bb = (BB) {0} ;
  while (channelGet (pp->aeChan, &bb, BB))
    {
      BigArray aa = bb.aligns ;
      t1 = clock () ;
      if (0)
	showBigAli(aa) ;
      if (aa && bigArrayMax (aa))
	{
	  if (pp->sam || pp->bam || pp->hitsFormat || pp->tabular)
	    bigArraySort (aa, saAlignOrder) ;
	  if (pp->hitsFormat)
	    exportDo (pp, &bb) ;
	  if (pp->tabular)
	    saExportTabular (aots[bb.run], pp, &bb) ;
	  if (pp->sam || pp->bam)
	    {
	      ACEOUT ao = aos[bb.run] ;
	      ACEOUT aoe = aoes[bb.run] ;
	      if (! ao)
		messcrash ("canot open the sam/bam file") ;

	      saSamExport (ao, aoe, pp, &bb) ;
	    }
	  t2 = clock () ;
	  saCpuStatRegister ("8.Export_ali", pp->agent, bb.cpuStats, t1, t2, aa ? bigArrayMax (aa) : 0) ;
	  n = channelCount (pp->plChan) ;
	  nG += bb.length / 1.0e+9 ;
	  ++nn ;
	  if (t2 - t1 > dt) 
	    {
	      printf ("--- %s: Exported %d/%d blocks, run %s, %lu reads, %lu ali, %.2f Gbases\n", timeBufShowNow (tBuf), nn, n, dictName (pp->runDict, bb.run), bb.nSeqs, bb.nAli, nG) ;
	      t1 = clock () ;
	    }
	}

      channelPut (pp->doneChan, &bb, BB) ;
    }

  n = channelCount (pp->plChan) ;
  if (0) printf ("--- %s: Export closes doneChan at %d\n", timeBufShowNow (tBuf), n) ;
  channelCloseSource (pp->doneChan) ;
  

  ac_free (h) ;
  return ;
} /* export */


/**************************************************************/
/**************************************************************/
#ifdef USE_TORCH
pthread_mutex_t torchMutex[16] ;   /* initialised once in saMain / saTorchInit path */
static atomic_int      torchNext ;
/* ------------------------------------------------------------------ *
 * PATH A wrapper: CPU seeds already in bb->cwsN[p].                 *
 * Returns TRUE on success, FALSE if torch unavailable (CPU fallback).*
 * ------------------------------------------------------------------ */
BOOL saTorchWrapJoinSort (const PP *pp, BB *bb)
{
  int p, NN = pp->nIndex ;
  const uint32_t *cws_ptr[NN] ;
  long            cws_n  [NN] ;
  const uint32_t  *sm_out ;
  long            sm_count = 0 ;

  if (!pp->torch) return FALSE ;

  for (p = 0 ; p < NN ; p++)
    {
      if (bb->cwsN && bb->cwsN[p] && bigArrayMax (bb->cwsN[p]) > 0)
        {
          cws_ptr[p] = bigArrp (bb->cwsN[p], 0, uint32_t) ;
          cws_n  [p] = bigArrayMax (bb->cwsN[p]) ;
        }
      else
        {
          cws_ptr[p] = NULL ;
          cws_n  [p] = 0 ;
        }
    }

  sm_out = saTorchJoinSort (pp->torch, NN,
                             cws_ptr, cws_n, &sm_count) ;
  if (!sm_out) return FALSE ;

  /* loan is valid until next torch call — copy immediately          */
  bb->sms = bigArrayHandleCreateNoInit (sm_count, SEEDMATCH, bb->h) ;
  bigArrayMax (bb->sms) = sm_count ;
  memcpy (bigArrp (bb->sms, 0, SEEDMATCH),
          sm_out,
          (size_t)sm_count * sizeof (SEEDMATCH)) ;

  return TRUE ;
}

/* ------------------------------------------------------------------ *
 * PATH B wrapper: GPU seed extraction from bb->globalDna.           *
 * Requires bb->dnaOffsets and bb->dnaLengths pre-built by parser.   *
 * Returns TRUE on success, FALSE → CPU fallback.                    *
 * ------------------------------------------------------------------ */
BOOL saTorchWrapCodeJoinSort (const PP *pp, BB *bb)
{
  const uint32_t *sm_out ;
  long           sm_count = 0 ;

  if (!pp->torch) return FALSE ;
  if (!bb->globalDna || !bb->dnaOffsets || !bb->dnaLengths) return FALSE ;

  long total_bases = bigArrayMax (bb->globalDna) ;
  int  iaMax       = arrayMax (bb->dnaOffsets) ;

  sm_out = saTorchCodeJoinSort (
               pp->torch,
               bigArrp (bb->globalDna, 0, uint8_t),
               total_bases,
               arrp (bb->dnaOffsets, 0, uint32_t),
               arrp (bb->dnaLengths, 0, uint32_t),
               iaMax,
               &sm_count) ;

  if (!sm_out) return FALSE ;

  bb->sms = bigArrayHandleCreateNoInit (sm_count, SEEDMATCH, bb->h) ;
  bigArrayMax (bb->sms) = sm_count ;
  memcpy (bigArrp (bb->sms, 0, SEEDMATCH),
          sm_out,
          (size_t)sm_count * sizeof (SEEDMATCH)) ;

  return TRUE ;
}

#endif /* USE_TORCH */
/**************************************************************/
/**************************************************************/

#ifdef USE_GPU
static pthread_mutex_t gpu_mutex = PTHREAD_MUTEX_INITIALIZER ;

GPUIndex* GPUIndexNew(const PP* p, BB* bbG)
{
  CW *parts [NN] ;
  long int sizes [NN] ;
  
  for (int k = 0 ; k < NN ; k++)
    {
      parts[k] = bigArrayp (bbG->cwsN[k], 0, CW);
      sizes[k] = bigArrayMax (bbG->cwsN[k]) ;
    }
  
  GPUIndex* result = GPUIndexCreate(parts, sizes, NN);
  
  for (int k = 0 ; k < NN ; k++)    /* data are transferred, free on CPU */
    { ac_free (bbG->cwsN[k]) ; bbG->cwsN[k] = 0 ; }	  

  return result;
}

static BOOL saGpuSortJoinSort (const PP *pp, BB *bb)
{
  CW *parts[NN] ;
  long int sizes[NN] ;
  BOOL debug = TRUE ;
  
  for (int k = 0 ; k < NN ; k++)
    {
      parts[k] = bigArrayp (bb->cwsN[k], 0, CW);
      sizes[k] = bigArrayMax (bb->cwsN[k]);
    }
	 
  pthread_mutex_lock (&gpu_mutex) ;
  char tBuf[25] ;
  if (debug) fprintf (stderr, "%s: agent %d lane %d launch GPU\n", timeBufShowNow (tBuf), bb->readerAgent, bb->lane) ;	   
  
  /* Register each CW partition as pinned, transfer, then unregister.
   * cudaHostRegister pins the existing posix_memalign buffer in place
   * no copy, no new allocation, full PCIe bandwidth for the upload.
   */
  long int N = saGPUMatchHits (pp->bbG.gpu_idx, parts, sizes, NN) ;
  for (int k = 0 ; k < NN ; k++)      /* data are transferred, free on CPU */
    { ac_free (bb->cwsN[k]) ; bb->cwsN[k] = 0 ; }	  
  
  /* allocate host memory for seed matches, number of records */
  bb->sms = bigArrayHandleCreateNoInit (N, SEEDMATCH, bb->h) ;
  bigArrayMax (bb->sms) = N ;

  saGPUMatchHitsCopyToHost (pp->bbG.gpu_idx, bigArrayp (bb->sms, 0, SEEDMATCH)) ;

  if (debug) fprintf (stderr, "%s: agent %d lane %d received %ld  sms from GPU\n", timeBufShowNow (tBuf), bb->readerAgent, bb->lane, N) ;	   
  pthread_mutex_unlock (&gpu_mutex) ;


  return TRUE ;
} /* saGpuSortJoinSort */
#endif

/**************************************************************/

static void saCpuSortJoinSort (const PP *pp, BB *bb)
{
  long int nn = 0 ;
  /* sort the read seeds */
  for (int k = 0 ; k < NN ; k++)
    if (bb->cwsN[k])
      bb->gpu += saSort (bb->cwsN[k], 1) ; /* cwOrder */
  if (bb->cwsShort)
    bb->gpu += saSort (bb->cwsShort, 1) ; /* cwOrder */
  /* match the sorted read seeds to the sorted target seeds */
  if (bb->length)
    nn = matchSeeds (pp, &(pp->bbG), bb) ;

  /* sort the matches  */
  if (nn)
    saSort (bb->sms, 4) ;   /* faster than    bigArraySort (bb->sms, seedMatchOrder) ; */
  return ;
} /* saSortJoinSort */

/**************************************************************/

static void saSortJoinSort (const PP *pp, BB *bb)
{
  BOOL smsDone = FALSE ;

#ifdef USE_GPU
  /* This implemetation does not require to sort the bb->cwsN[]
   * The sorting is done on the GPU
   */
  if (0 && ! smsDone && bb->length > (0x1 << 21))
    smsDone = saGpuSortJoinSort (pp, bb) ;
#endif   

#ifdef USE_TORCH
  if (! smsDone && pp->torch && ! bb->cwsShort && bb->length > (0x1 << 1))  // << 21, the short seeds are only matched on the CPU
    {
      /* Prepare per-read offset and length arrays for the GPU seed extractor */
      int ia, iaMax = arrayMax (bb->dnas) ;
      const int minLn = pp->seedLength ;
      unsigned char *cp0 = bb->saParse->dnaBuffer ;

      Array sOff = bb->dnaOffsets = arrayHandleCreate (iaMax, unsigned int, bb->h) ;
      Array sLen = bb->dnaLengths = arrayHandleCreate (iaMax, unsigned int, bb->h) ;

      array (sOff, 0, unsigned int) = 0 ;   /* sentinel */
      array (sLen, 0, unsigned int) = 0 ;

      for (ia = 0 ; ia < iaMax ; ia++)
        {
          Array dna = arr (bb->dnas, ia, Array) ;
	  unsigned int ln = dna ? arrayMax (dna) : 0 ;
	  if (ln >= minLn)
	    {
	      unsigned char *cp = arrp (dna, 0, unsigned char) ;
	      array (sOff, ia, unsigned int) = (unsigned int)(cp - cp0) ;
	      array (sLen, ia, unsigned int) = ln ;
            }
	  else
	    {
	      array (sOff, ia, unsigned int) = 0 ;
	      array (sLen, ia, unsigned int) = 0 ;
	    }
        }
      arrayMax (sOff) = iaMax ;
      arrayMax (sLen) = iaMax ;

      /* PATH B: GPU seed extraction + join + sort -> TORCHMATCH     */
      {
        long           tm_count    = 0 ;
        long           total_bases = arrayMax (bb->saParse->dnaArray) ;
        unsigned char *cp0 = arrayp (bb->saParse->dnaArray, 0, unsigned char) ;
	
        int g = (int)(atomic_fetch_add (&torchNext, 1) % (unsigned)pp->nGpu) ;
        pthread_mutex_lock (&torchMutex[g]) ;
	
        const uint32_t *tm_out =
          saTorchCodeJoinSort (pp->torchDev[g],
                               cp0,
                               total_bases,
                               arrp  (sOff, 0, uint32_t),
                               arrp  (sLen, 0, uint32_t),
                               iaMax,
                               &tm_count) ;
 
        if (tm_out && tm_count > 0)
          {
            bb->sms = bigArrayHandleCreateNoInit (tm_count, TORCHMATCH, bb->h) ;
            bigArrayMax (bb->sms) = tm_count ;
            memcpy (bigArrp (bb->sms, 0, TORCHMATCH),
                    tm_out,
                    (size_t)tm_count * sizeof (TORCHMATCH)) ;
            smsDone = TRUE ;
          }
	
        pthread_mutex_unlock (&torchMutex[g]) ;
      }
 
      

    }
#endif
  
  /* fall back on CPU */
  if (! smsDone)   
    saCpuSortJoinSort (pp, bb) ;

  return;
} /* saSortJoinSort */

/**************************************************************/

typedef struct rpairStruct { Array dna1, dna2 ; int id, mult ;} RPAIR ;

static int rPairOrder (const void *a, const void *b)
{

  return 0 ;
}

static BOOL dnaDiffer (Array dna1, Array dna2)
{
  if (dna1 == dna2)
    return FALSE ;
  return FALSE ;  
}

static BOOL saIsRunRepeated (const PP *pp, BB *bb)
{
  BOOL isRepeated = FALSE ;
  AC_HANDLE h = ac_new_handle () ;
  
  if (bb->gzBuffer) /* fasta buffer method 2025 */
    saParseGzBuffer (pp, bb) ;
  else if (bb->r1Buffer) /* fasta buffer method 2026 */
    saScan (pp, bb) ;
  int id, idMax = bigArrayMax (bb->dnas) / 2 - 1 ;  /* dnas contains dna and dnaR */
  Array rps = arrayHandleCreate (idMax/2 + 1, RPAIR, h) ;
  RPAIR *rp, *rp2 ;
  int irp = 0, ii, jj ;
  
  for (id = 1 ; id < idMax ; id+=2)
    {
      rp = arrayp (rps, irp++, RPAIR) ;
      rp->id = id ;
      rp->dna1 = arr (bb->dnas, id, Array) ;
      rp->dna2 = arr (bb->dnas, id + 1, Array) ;
      rp->mult = 1 ;
    }
  arraySort (rps, rPairOrder) ;
  rp = rp2 = arrayp (rps, 0, RPAIR) ;
  for (ii = jj = 0 ; ii < irp ; ii++, rp++)
    {
      if (dnaDiffer (rp->dna1, rp2->dna1) ||
	  dnaDiffer (rp->dna2, rp2->dna2)
	  )
	{
	  rp2++ ; jj++ ;
	  if (rp2 < rp) { *rp2 = *rp ; }
	}
      else
	rp2->mult++ ;
    }

  ac_free (h) ;

  return isRepeated ;  
} /* saIsRunRepeated */

/**************************************************************/

static void wholeWork (const void *vp)
{
  BB bb = {0} ;
  const PP *pp = vp ;
  BB bbG = pp->bbG ;
  long int nReads = 0, nnReads = 0 ;
  char tBuf[25] ;

  clock_t  t1, t2, t01, t02 ;

  t01 = clock () ;

  while (channelGet (pp->lcChan, &bb, BB))
    {
      long int nn = 0 ;

      t1 = clock () ;

      bb.readerAgent = pp->agent ;
      /* code words */
      if (! bb.dnas) /* precomputed if bb.lane==1 */
	{
	  if (bb.gzBuffer) /* fasta buffer method 2025 */
	    saParseGzBuffer (pp, &bb) ;
	  else if (bb.r1Buffer) /* fasta buffer method 2026 */
	    saScan (pp, &bb) ;
	}
      
      if (pp->debug)
	{
	  nReads = bigArrayMax (bb.dnas) / 2 - 1 ;  /* dnas contains dna and dnaR */
	  nnReads += nReads ;
	  printf ("+++ %s: Start wholeWork agent %d, lane %d, %ld nSeqs %ld reads %ld cumul %ld bases against %ld target bases\n"
		  , timeBufShowNow (tBuf), pp->agent, bb.lane
		  , bb.nSeqs, nReads, nnReads, bb.length, bbG.length) ;
	}

      if (bb.isPilot)
	saPilotSave (&bb) ;
      if (saCodeSequenceSeeds (pp, &bb, pp->iStep))
	saCodeShortSeeds (pp, &bb) ;
      saSortJoinSort (pp, &bb) ;
      saAlignDo (pp, &bb) ;  /* the pilot fixes the parameters of its run */
      if (bb.pilot && bb.redoPilot)
	{ /* code the pilot block again, now that we know the adaptors and the other parameters of the run */
	  saPilotRestore (&bb) ;
	  if (saCodeSequenceSeeds (pp, &bb, pp->iStep))
	    saCodeShortSeeds (pp, &bb) ;
	  saSortJoinSort (pp, &bb) ;
	  saAlignDo (pp, &bb) ;
	}
      if (pp->bbG.cwsShort)
	saShortCount (pp, &bb) ;
      if (bb.shortMode)
	saUnalignedCollect (pp, &bb) ;

      t2 = clock () ;
      saCpuStatRegister ("5.WholeWork", pp->agent, bb.cpuStats, t1, t2, nn) ;
      t02 = clock () ;
      saCpuStatRegister ("5.WholeWorkE", pp->agent, bb.cpuStats, t01, t02, nn) ;
      t01 = t02 ;
      channelPut (pp->aeChan, &bb, BB) ; /* do not use bb after this line, it may already be freed */
    }
  
  channelCloseSource (pp->aeChan) ;
  return ;
} /* wholeWork */

/*************************************************************************************/

static void reportRunStats (PP *pp, Array runStats)
{
  AC_HANDLE h = ac_new_handle () ;
  Array aa = runStats ;
  RunSTAT *s0 = arrayp (aa, 0, RunSTAT) ;

  printf ("\n####### Global Statistics, see details in file %srunStats.tsf", pp->outFileName ? pp->outFileName : "") ;
  if (pp->runName) printf ("\n#:Run\t%s", pp->runName) ;
  if (pp->method) printf ("\n#:Method\t%s", pp->method) ;
  
  printf ("\n#:Pairs\t%ld", s0->p.nPairs) ;
  printf ("\n#:Pairs_aligned\t%ld\t%.3f%%", s0->nPairsAligned, 100.0 * s0->nPairsAligned/ (0.0000001 + s0->p.nPairs)) ;
  printf ("\n#:CompatiblePairs\t%ld\t%.3f%%", s0->nCompatiblePairs, 100.0 * s0->nCompatiblePairs/ (0.000001 + s0->nPairsAligned)) ;

  printf ("\n\n#:Reads\t%ld", s0->p.nReads) ;
  if (pp->nRawReads) printf ("\n#:RawReads\t%ld", pp->nRawReads) ;
  printf ("\n#:Reads_aligned\t%ld\t%.3f%%", s0->nMultiAligned[0], 100.0 * s0->nMultiAligned[0]/ (0.0000001 + s0->p.nReads)) ;
  printf ("\n#:PerfectReads\t%ld\t%.2f%%", s0->nPerfectReads, (100.0 * s0->nPerfectReads)/(s0->p.nReads + .000001)) ;
  printf ("\n#:LowEntropyReads\t%ld\t%.2f%%", s0->p.lowEntropy, (100.0 * s0->p.lowEntropy)/(s0->p.nReads + .000001)) ;
  printf ("\n#:TooShortReads\t%ld\t%.2f%%", s0->p.tooShort, (100.0 * s0->p.tooShort)/(s0->p.nReads + .000001)) ;

  printf ("\n#:Introns_supports %ld, gt_ag %ld, ct_ac %ld, stranding %.2f%%\n"
	  , s0->gt_ag_Support + s0->ct_ac_Support 
	  , s0->gt_ag_Support
	  , s0->ct_ac_Support 
	  , s0->intronStranding
	  ) ;
  printf ("\n#:Supported_introns\t%ld", s0->nrSupportedIntrons[4]) ;


  printf ("\n\n#:Bases\t%ld", s0->p.nBase1 + s0->p.nBase2) ;
  if (pp->nRawBases) printf ("\n#:RawBases\t%ld", pp->nRawBases) ;
  printf ("\n#:Bases_aligned\t%ld\t%.3f%%"
	  , s0->nBaseAligned1 + s0->nBaseAligned2
	  , 100.0*(s0->nBaseAligned1 + s0->nBaseAligned2)/(.0001 + s0->p.nBase1 + s0->p.nBase2)
	  ) ;

  printf ("\n#:Mismatches\t%ld\t%.5f%%"
	  , s0->nErr
	  , 100.0 * s0->nErr /(.0001 + s0->nBaseAligned1 + s0->nBaseAligned2)
	  ) ;
  

  printf ("\n") ;
  ac_free (h) ;
} /* reportRunStats */

static void releaseGenomeIndex (PP *pp)
{
#ifdef USE_GPU
  GPUIndexFree (pp->bbG.gpu_idx); /* release the genome index on the GPU */
#endif
#ifdef USE_TORCH
  /* release the genome index on the GPU */
  {
    int g ;
    for (g = 0 ; g < pp->nGpu ; g++)
      saTorchFree (pp->torchDev[g]) ;
    pp->torch = NULL ;
  }
#endif
  /* all runs are processed free the genome index */
  for (int k = 0 ; k < NN ; k++)
    {
      if (pp->bbG.cwsN && pp->bbG.cwsN[k]) ac_free (pp->bbG.cwsN[k]) ; 
      if (pp->bbG.cwsU && pp->bbG.cwsU[k]) ac_free (pp->bbG.cwsU[k]) ; 
      if (pp->bbG.cwsP && pp->bbG.cwsP[k]) ac_free (pp->bbG.cwsP[k]) ; 
    }
  ac_free (pp->bbG.cwsShort) ;
  ac_free (pp->bbG.cwsN) ; 
  ac_free (pp->bbG.cwsU) ;
  ac_free (pp->bbG.cwsP) ; 

  if (pp->bbG.dnas)
    {
      Array dna = 0 ;
      int iMax = arrayMax (pp->bbG.dnas) ;
      for (int i = 1 ; i < iMax ; i++)
	{  /* the dna array points into the memory mapped globalTargetDna array */
	  dna = arr (pp->bbG.dnas, i, Array) ;
	  if (dna->lock)
	    {
	      dna->base = 0 ;
	      arrayUnlock (dna) ;
	    }
	} 
      pp->bbG.dnas = 0 ;
      if (1) /* use valgrind if double freed errors occur */
	ac_free (pp->bbG.h) ;
    }



} /* releaseGenomeIndex */

/*************************************************************************************/
/*************************************************************************************/
/***************************** Public interface **************************************/
/*************************************************************************************/

void saUsage (char *message, int argc, const char **argv)
{
  int i ;

  if (message)
    {
      fprintf (stderr, "########## ERROR : %s\n", message) ;
      fprintf (stderr, "########## Please try : sortalign -h\n\n") ;
    }
  else if (argc == 0)
    {

      fprintf (stderr,
	       "// Usage: sortalign  <parameters> \n"
	       "//      try: -h --help --version\n"
	       "//\n"
	       "// EXAMPLES:\n"
	       "//      sortalign --createIndex XYZ -t target.fasta (needed once)\n"
	       "//      sortalign --index XYZ -i f_1.fastq.gz+f_2.fastq.gz --wiggles -o results/xxx \n"
	       "//      sortalign --index XYZ -i SRR35876976  -o results/xxx \n"
	       "//\n"
	       "// OBJECTIVE:\n"
	       "//    Sort align maps deep-sequencing files and can export at once alignments, coverage plots, introns.\n"
	       "//      On the first pass, sortalign analyses the (-t or -T) target(s) and creates a binary index.\n"
	       "//      On subsequent calls, sortalign memory maps the index and analyses the (-i or -I) sequence files.\n"
	       "//      All output files use the -o parameter (we recommend to give the name of a directory) as prefix.\n"
	       "//    The amount of data to be analysed can be large (say 100 Gbases), as it is processed in batches.\n"
	       "//      Depending on the  hardware, using 10 to 20 CPUs, it may process up to 1 Gigabases of human RNA-seq per minute\n"
	       "//      On human or mouse, the program requires around (30 + nB) gigabytes of RAM (see --nB --nA options).\n"
	       "//    Sequence files can be provided locall, or automatically downloaded from SRA as in the EXAMPLES above.\n"
	       "//\n"
	       "// TARGET CREATION:\n"
	       "// --createIndex <directory_name>\n"
	       "// --seedLength <int> : default 18 for targets > 256 Mb, 16 for targets > 1 Mb, 14 below, min 8, max 19\n"
	       "// --maxTargetRepeats <int> : default[81], do not index highly repeated target words\n"
	       "// -t <fasta_FileName>\n"
	       "//    Single target, for example a fasta file containing all the chromosomes of a given organism\n"
	       "// -T <target_configuration_fileName>\n"
	       "//    A tab delimited file describing a more complex protocol\n"
	       "//    Each line describes a target class, in a class specific format:\n"
	       "//      Column 1: the target class, a single letter\n"
	       "//         G: Genome fasta files, RNA will be aligned on the genome jumping introns\n"
	       "//         M: Mitochondial fasta file\n"
	       "//         C: Chloroplast fasta file\n"
	       "//         R: Ribosomal RNA fasta file\n"
	       "//         E: Control sequences (i.e. ERCC)\n"
	       "//         A: Annotation, known introns and transcripts,\n"
	       "//            The A file must be of type .gtf, .gff, .gff3 [.gz], or .introns.\n"
	       "//            In each case the the chromosome name (column 1) must match the G fasta file(s).\n"
	       "//            In gtf/gff format the code expects (at least) 7  columns chrom/method/tag/a1/a2/./[+|-]\n"
	       "//               tag : [exon] other lines are ignored,\n"
	       "//               a1 a2 : the positions of the first and last base of the exon.\n"
	       "//               strand : [+|-] indicates the strand, a1 < a2, and the coordinates are 1-based.\n" 
	       "//            In .introns format the code expects 3 columns chrom/a1/a2\n"
	       "//               a1 a2 : give the positions of the 2 G of the Gt_aG motif,\n"
	       "//               on the top strand a1 < a2, on the bottom strand a1 > a2.\n"
	       "//            Please create the .introns file if the gff/gtf file is not available\n"

	       "//         B: Frequent bacteria contaminants fasta file.\n"
	       "//         V: Frequent virus contaminants fasta file.\n"
	       "//         Any other upper-case letter: another set of targets, for example T: transposons\n"
	       "//         a-z: Short targets, i.e. micro-RNAs, tRNAs ... at most 8 Mb in total, for example  m  miRNA.fasta.gz\n"
	       "//            They are indexed in addition with seeds of 9 bases, used if the library contains short reads\n"
	       "//            Their reads are counted in <run>.shortCounts.tsf\n"
	       "//      Column 2: the file name. Use several lines if a class (G, ...) contains several files.\n"
	       "//      Column 3: optional, bonus=<int> overrules the default bonus of the class, i.e. bonus=2\n"
	       "//           The alignments to this class score bonus * errCost higher (lower if negative)\n"
	       "//           defaults:  G:0  M,C:1  B,V:-3  a-z:1  other classes:2 below 8 Mb, 0 above\n"
	       "//\n"
	       "// SEQUENCE FILES  TO BE ANALYZED:\n"
	       "// -x, --index <directory_name> : a directory of index files created  previously using --createIndex\n" 
	       "// -r, --run <runName>   [default -]  : global run name\n"
	       "// -i <sequence_fileName[s]> \n"
	       "//       example 1:   -i f0.fasta,f1.fasta.gz,f2.fastq,f3.fastq.gz,f4.raw,f5.fasta\n"
	       "//        Align files f0 to f5, possibly using different formats.\n"
	       "//       example 2:   -i f1_1.fastq+f1_2.fastq,f2_1.fastq.gz+f2_2.fastq.gz\n"
	       "//        Align read pairs, again possibly using different formats.\n"
	       "//     The file format is implied by the file name, or may be provided explicitly using\n"
	       "//       --raw   | --fasta  | --fastq | --fastc | --interleaved\n"
	       "//        interleaved fasta and fastq files present paired end reads as consecutive records\n" 
	       "//     for example when using  '-i - ' to pipe sequence files into the pipeline\n"
	       "//       example 3: zcat fx.*.fastq.gz | sortalign -x XYZ -i --fastq -o results/fx\n"
	       "// --srr <SRR1,SRR2,...> : a list of SRA runs, equivalent to -i SRR1,SRR2,...\n"
	       "// -I <config_fileName>\n"
	       "//     A more precise definition of a set of sequencing files to be analysed\n"
	       "//     Each line contains 1 to 3 tab separated columns\n"
	       "//          FileName[s]  RunName Descriptors\n"
	       "//     Example:\n"
	       "//          f1.fasta run1 RNA,Nanopore\n"
	       "//          f_R1.gz+f_R2.gz  run2  DNA,fastq,Illumina\n"
	       "//        A table with a single column of sequence files is acceptable, the format will be deduced from the file names\n"
	       "//     1: File name, mandatory\n"
	       "//        For paired end sequencing, provide, as in the second example (f1.F+f1.R), two file names separated by a plus\n"
	       "//         A file named (.fa, .fasta, .fastq, .fastc) implies that format, the file may be gzipped (.gz)\n"
	       "//         A file named (SRR[0-9]*) implies direct SRA download, with optional caching in the ./SRA directory\n"
	       "//        Or use interleaved files"
	       "//         A file named (.sample_12.fasta.gz) is a fasta file with read-pairs on successive lines\n"
	       "//     2: Run name, optional,the name must not contain spaces or special characters, as it will be used to name subdirectories\n"
	       "//     3: Descriptors, optional, the options are coma separated, possibilities are\n"
	       "//        DNA/RNA : [default RNA], if DNA sortalign will not clip polyA or jump introns\n"
	       "//        Machine : [default Illumina], one of Illumina, PacBio, Nanopore,..\n"
	       "//        Adaptors=atagg,cctg   run specific adaptor sequences\n"
	       "//        Format : [default fasta], one of sra, raw, fasta, fastq, fastc, only needed if not implied by the file name\n"
	       "//                                  sample_12.fasta, sample_12.fastq indicate interleaved files\n"	
	       "//  --sra\n  : implied if the run is called SRR*"
	       "//    When the requested sequences are is SRA format they are automatically downloaded from NCBI SRA archive\n"
	       "//  --sraCaching\n"
	       "//    When the requested sequences are is SRA format they are automatically downloaded from NCBI SRA archive\n"
	       "//    If --sraCaching is set, data are saved as (large) .fastq.gz or .fasta.gz in the ./SRA local directory\n"
	       "//    Paired end runs are stored as interleaved .sample_12.fasta.gz (default) or .sample_12.fastq.gz (if --fastq is set)\n"
	       "//    Or as pairs of files _R1.fastq.gz, _R2.fastq.gz\n"
	       "//    This is only useful if you intend to align these sequences several times or reuse them in other programs\n" 
	       "//  --sraDownload SRR123,SRR456,SRR999 [--fasta] [--fastq] [--split_pairs]\n"
	       "//    Just download a set of SRR entries into the cache directory ./SRA/SRR123.fasta.gz ... \n"
	       "//    the format is .fasta (default) or .fastq (if --fastq is set)\n"
	       "//    Paired end data are interleaved by default (.sample_12.fasta.gz) unless --split_pairs is set\n"
	       "//    This command is optional, since sortalign provides direct SRA access\n"
	       "//    --maxGB <float> : [default no limit]\n"
	       "//      Limit the sraDownload to <float> Gigabases per SRR entry\n" 
	       "//  --gzi\n"
	       "//    Forces decompression of the input files, useful when piping into sortalign\n"
	       "//    All files named *.gz are automatically decompressed\n"
	       "// OUTPUT:\n"
	       "// -o <outFileNamePrefix> [default stdout]\n"
	       "//   All output files will share this prefix, large outputs are split\n"
	       "//   Examples : -o x/y/z  all output files will be named x/y/z.something\n"
       	       "//              -o x/y/   all output files will be named x/y/something\n"
	       "// --gzo : the output files will be gziped (data downloaded from SRA are always gzipped)\n" 

	       "// ALIGNMENT FORMAT:\n"
	       "//   By default, the aligments are exported in .hits format\n"
	       "//   To request bam/sam or to skip these files use\n"
	       "// --no_ali : do not export the alignements (or the introns unless --introns is set)\n"
	       "// --sam : export the alignment in sam format\n"
	       "// --bam : export the alignment in bam format\n"
	       "// --hits : also export .hits in addition to sam/bam\n"
	       "//   In a short-read library, if the index contains some short targets (classes a-z)\n"
	       "//     the most frequent unaligned sequences are exported in <run>.unaligned.tc\n"
	       "//     format: atgc...(tab)count, at most 10000 sequences, down to 1/1000 of the top count\n"
	       "//    --quality_factors: export in sam/bam the quality factors read fro SRA or from fastq files\n"
	       "//      These coefficients are not used by this aligner, just echoed to sam/bam on request\n"
	       "//\n"
	       "// DATA FILTERS:\n"
	       "// --minReadLength  <int> : [default: the seed length of the index]\n"
	       "//     Drop reads shorter than this limit\n"
	       "//     A value smaller than the seed length is raised to the seed length\n"
	       "//     except in a short-read library, where the default is 12 if the short targets do not exceed 0.25 Mb\n"
	       "// --minEntropy  <int> : [default: minAli/2] minimal base-4 entropy of a read and of its aligned part\n"
	       "//     The unit is one base: in 22 bases, a random sequence has an entropy of about 18, (AC)n of 5, a polyA of 0\n"
	       "//     A sequence with entropy above half the length of the read is never dropped\n"
	       "//     The value 0 disables this filter\n"
	       "// REQUEST\n"
	       "// --RNA | --DNA : [optional] the code automatically distinguises RNA from DNA\n"
	       "//     By setting one of these option, you impose the alignment mode, otherwise you let the code choose\n"
	       "//     In RNA mode, the code favors introns and detects polyA tails\n"  
	       "// --align : [default] Extend the seed alignments hopefully to full read length\n"
	       "// --do_not_align : do not align, just test the validity of the index directory\n"
	       "//     The score s is computed as s = #aligned bases - errCost * #errors\n"
	       "//   --minAli <int> : minimal length of the alignment on the long targets, unless the whole read is aligned\n"
	       "//       [default: half the average aligned length of the first reads of the run, at most 30]\n"
	       "//   --minScore <int> : minimal score of the alignment on the long targets\n"
	       "//       [default: the length of a match not expected by chance, i.e. 19 for a bacteria, 23 in human]\n"
	       "//       In a short-read library, both defaults are the length of a match not expected by chance,\n"
	       "//       given the length of the read and of the targets, i.e. 21 for a 22 bases read in human\n"
	       "//   --shortMinAli <int> : minimal length and minimal score of the alignment on the short targets, class [a-z]\n"
	       "//       [default: computed as above from the cumulated length of the short targets, i.e. 15 for a 22 bases read\n"
	       "//        on 0.25 Mb of short targets. We recommend not to modify it]\n"
	       "//   --errCost <int> : [default 4 or 8, selected from the first reads of the run] cost of substitition, or short indel up to 3 bases\n"
	       "//   --errMax <int> : [default NA] maximal number of mismatches in any (partial) alignment\n"
	       "//   --errRateMax <int> : [default 12] maximal percentage of mismatches in any (partial) alignment\n"
	       "//   --no_splice : only accept comtinuous alignments, [by default search also spliced alignments]\n"
	       "//   --maxIntron [default 1000000] : max intron size\n"
	       "//   --ignoreIntronSeeds [default FALSE] : do not use the known introns provided in class A in the -T config file\n"
	       "//   --adaptor1 atgc : Read 1 exit adaptor, as exported in file <run>.overhang3prime.tsf\n"
	       "//   --adaptor2 ggct : Read 2 exit adaptor, as exported in file <run>.overhang5prime.tsf\n"
	       "// --wiggles  : Report target coverage wiggles in UCSC BF (fixed) format\n"
	       "// --introns  : [default] Report intron support\n"
	       "// (--snp : not yet ready) Report candidate SNP counts (substitutions and short indels)\n"
	       "// STEPPING\n"
	       "// --step <int>, take a seed every <int> base\n"
	       "//   while createIndex, the default is 2 for targets < 1Mb, 4 for larger targets, 6 would accelerate the code\n"
	       "//      an odd value is raised to the next even value\n"
	       "//   while analysing the reads, the default is the step of the index. --step 1 would increase sensitivity\n"
	       "//\n"
	       "// OPTIONAL TECHNICAL PARAMETERS\n"
	       "//   Unless the program refuses to run, it is probably best not to specify these parameters\n"
	       "//   The program sortalign is parallelized and synchronized by GO-language like channels\n"	
	       "//     This is very different from the way most C programs are parallelized\n"
	       "//     All code layers execute at the same time, the work-load among layers is self balancing\n"
	       "//     and each agent and communication channel runs in its own virtual thread.\n"
	       "//   There is no limit to the size of the input, as data continuously flow in and out\n"
	       "// --nA or --nAgents <int> : [default 3/2 * number of CPUs] number of agent in each code layer\n"
	       "// --nB or --nBlocks <int> : [default 3/2 * default nAgents] number of simultaneous data blocks circulating in the pipeline\n"
	       "// --bMax <int> : [default 3] (range 1--1024) max number of mega-bases in a data block.\n"
	       "// --NN <int> : [default 16] split the seed files in NN parts, allowed values (1,2,4,8,16,32,64)\n"
	       "//              seedLength > 16 imply NN >= 4^(sedLength - 16)\n"
	       "// --max_threads <int>  : [default: half the limit of the system, or 64 if unlimited, min 24] maximal number of simultaneous UNIX threads\n"
	       "//    Do not impose a low value, like --max_threads 8 or 16, the code will not run correctly\n"
	       "//    Possible values are \n"
	       "//        --nBlocks 1 : for a small test\n"
	       "//        --nAgents 10 --nBlocks 10 --max_threads 128 : uses less than 32 Gbytes of RAM\n"
	       "//        --nAgents 20 --nBlocks 30 --max_threads 512 : on a large machine\n"
	       "//    These parameters do not limit the amount of data to be processed, they affect the speed\n"
	       "//    If no message is emited within the first minute, the computer is overloaded,\n"
	       "//    please try to increase --max_threads to 256 or 512. alternativelly lower --nAgents and --nBlocks\n"
	       "//      The code is using virtual threads, at least one by agent and by communication channels.\n"
	       "//\n\n"
	       ) ;
    }
  else
    {
      fprintf (stderr,
	       "########## ERROR: I do not understand the argument%s ", argc > 2 ? "s" : "") ;
      for (i = 1 ; i < argc ; i++)
	fprintf (stderr, "%s ", argv[i]) ;
      fprintf (stderr, "\n##########\t It may have been misspelled or repeated\n") ; 
      fprintf (stderr, "##########\t Please try : sortalign -h\n\n") ;
    }
  exit (1) ;
} /* saUsage */

/*************************************************************************************/
/************ Public interface, get params, set channels and agents, launch **********/
/*************************************************************************************/

int main (int argc, const char *argv[])
{
  PP p ;
  BB bb ;
  Array cpuStats = 0 ;
  Array runErrors = 0 ;
  Array runFilesI = 0 ;
  Array runLanesI = 0 ;
  Array runLanesDoneI = 0 ;
  Array inArray = 0 ;
  long unsigned int nHits = 0, nSeqs = 0, nBaseAligned = 0 ;
  long unsigned int nerr = 0 ;   /* cumulated number of errors */
  long unsigned int aliDx = 0 ; /* cumulated aligned read length */
  long unsigned int aliDa = 0 ;  /* cumulated genome coverage */
  /*   long unsigned int intronSupports = 0 ;  // cumulated intronSupports */ 
  long unsigned int nAli = 0 ;
  BOOL debug = FALSE ;
  int n = 0 ;
  int nRunsDone = 0, nRunsToDo = 0 ;
  int nTargets = 0 ;
  long int skips0 = 0, skips1 = 0, skips2 = 0, skips3 = 0, skips4 = 0, skipsFound = 0, skipsNotFound = 0 ;
  char tBuf[25] ;
  char tBuf0[25] ;
  const char *species = 0 ;
  AC_HANDLE h ;
  int nAgents = 10 ;
  int channelDepth = 2 ;
  int bestGpu = -1 ;
  mytime_t t0, t1 ;
  
  freeinit () ; 
  messErrorInit (argv[0]) ;

  memset (&p, 0, sizeof (PP)) ;
  h = ac_new_handle () ;
  p.h = h ;

  if (0)
    {
      SCR scr = scratchCreate (0, h) ;
      BigArray a1, a = bigArrayHandleCreate (10, int, h) ;

      for (int ii = 0 ; ii < 4 ; ii++)
	{
	  bigArrayMax (a) = 0 ;
	  for (int j = 0 ;  j < 5 ; j++)
	    bigArray (a, j, int) = 10*ii + j ;
	  scratchPut (scr, a) ;
	}
      a1 = scratchWhole (scr, 0, int, h) ;
      printf ("a1Max = %ld\n", bigArrayMax (a1)) ;
      exit (0) ;
      
    }



  /**************************  trivial parameters *********************************/
  
  if (argc < 2)
    saUsage (0, 0, argv) ;
  if (getCmdLineBool (&argc, argv, "-help")  ||
      getCmdLineBool (&argc, argv, "--help") ||
      getCmdLineBool (&argc, argv, "-h")
      )
    saUsage (0, 0, argv) ; 
  if (getCmdLineBool (&argc, argv, "--newhelp"))
    saHelp () ;    
  if (getCmdLineBool (&argc, argv, "--devhelp"))
    saDevHelp () ; 

  if (getCmdLineBool (&argc, argv, "--version"))
    {
      fprintf (stderr, "sortalign version 0.1.96, apr 2027") ;
      exit (0) ;
    }     

  p.debug  = getCmdLineBool (&argc, argv, "--debug") ;
  p.debugP  = getCmdLineBool (&argc, argv, "--debugP") ;
  BOOL request_GPU = getCmdLineBool (&argc, argv, "--gpu") ;
  
  /**************************  SRA downloader *********************************/
  
  {{  /* --sraDownload SRR1,SRR2,,...
       * Just download SRA files from NCBI/SRA into the local SRA caching directory
       * This is not needed by the aligner, but is provided as a service to the user
       * since it costs us nothing as we have a real-time downloader a11vailable
       */
      
      const char *sraID = 0 ;
      if (getCmdLineText (h, &argc, argv, "--sraDownload", &sraID))
	{
	  char *cp = 0 ;

	  p.sraDownload = TRUE ;
	  p.fasta = getCmdLineBool (&argc, argv, "--fasta");
	  p.fastq = getCmdLineBool (&argc, argv, "--fastq");
	  p.fastc = getCmdLineBool (&argc, argv, "--fastc");
	  p.raw = getCmdLineBool (&argc, argv, "--raw");
	  p.sra = getCmdLineBool (&argc, argv, "--sra");
	  p.split_pairs = getCmdLineBool (&argc, argv, "--split_pairs") ;
	  p.interleaved = getCmdLineBool (&argc, argv, "--interleaved") ;
	  
	  if (getCmdLineFloat (&argc, argv, "--maxGB", &(p.maxSraGb)) )
	    if (p.maxSraGb <= 0)
	      saUsage ("--maxGB parameter should be positive", argc, argv) ;

	  /*****************  Check tat all parameters have been parsed *******************/
	  if (argc > 1)
	    saUsage (0, argc, argv) ;
	  cp = strnew (sraID, h) ;
	  while (cp)
	    {
	      char *cq = strchr (cp, ',') ;
	      if (cq) *cq = 0 ;
	      saParseSraDownload (&p, cp) ;
	      cp = cq ? cq + 1 : 0 ;
	    }
	  exit (0) ;
	}
    }}

  /***************************************************************************************/

  {{
      int n = 0 ;
      if (getCmdLineInt (&argc, argv, "--testRG", &(n)))
	{
	  getCmdLineText (h, &argc, argv, "-o", &(p.outFileName)) ;
	  saCreateRandomGenome (&p, n) ;
	  exit (0) ;
	}
    }}

#ifdef USE_TORCH  
  /* magic2_torch is called with this 'private' parameter
   * from the NUMA block below to verify that torch really works
   * before re-spawning the whole program to magic2_torch
   */

  if (getCmdLineInt (&argc, argv, "--testTorch", &bestGpu))
      return saTestTorch (bestGpu) ;
#endif
  
#ifdef __linux__
  /* ==================== LINUX ONLY ==================== */
  /******************** Hardware optimizer: NUMA + GPU ******************************************/
  /******************** Pin threads to least-used node; select GPU binary if available **********/
  /*
   * NUMA (Non-Uniform Memory Access) machines have several nodes, each with many CPUs.
   * Moving data across nodes is slow and costly.
   * This module finds, among the nodes that we are allowed to use, the least busy node
   * and relaunches the program pinned to that node,
   * adding --numactl to the command line to prevent recursion.
   *
   * If a CUDA-capable GPU is detected, magic2_gpu is spawned instead of magic2,
   * passing --gpu_device N to select the device with the most free memory.
   * This respawn happens even on single-node machines where NUMA binding is not needed.
   *
   * This system could be useful in other C programs using multithreading and large memory.
   */
  if (! p.debug && ! p.debugP &&
      ! getCmdLineBool (&argc, argv, "--numactl")  &&
      !  (getenv("INVOCATION_NOTIFICATIONS") &&
	  strstr(getenv("INVOCATION_NOTIFICATIONS"), "numactl")) &&
      isExecutableInPath ("numactl")   /* see w1/utils.c */
      )
    {
      int node    = saGetBestNumaNode () ;   /* 0 on single-node machine, -1 if no node is allowed */
      char cpus[4096] ;
      int bestGpu = -1 ;
      int ngpu    = (request_GPU ? saGetGpuInfo (&bestGpu) : 0) ;

      if (node >= 0 || ngpu > 0)   
	{
	  /* Choose binary: magic2_gpu if GPU detected and binary is present,
	   * otherwise magic2 (i.e. ourselves).                              */
	  const char *binary = argv[0] ;
	  if (ngpu > 0 && isExecutableInPath ("magic2_gpu")) 
	    binary = "magic2_gpu" ;
	  /* Verify magic2_torch runtime is fully operational before committing. */
	  if (ngpu > 0 && isExecutableInPath ("magic2_torch"))
	    {
	      char buf128[128] ;
	      snprintf (buf128, 128, "magic2_torch --testTorch %d", bestGpu) ;
	      int probe_rc = system (buf128) ;
	      if (probe_rc == 0)
		binary = "magic2_torch" ;
	      else
		fprintf (stderr,
			 "magic2_torch --torch-probe failed (rc=%d), falling back to magic2_gpu\n",
			 probe_rc) ;
	    }
	  /* Replace this process using execvp
	   *   the arguments are passed as they are, spaces and special characters are not seen by a shell
	   *   the caller directly receives the exit code of the aligner
	   */
	  const char *args[argc + 8] ;
	  int nArgs = 0 ;

	  /* NUMA binding always apply when node >= 0, even for GPU runs. */
	  if (node >= 0)
	    {
	      args[nArgs++] = "numactl" ;
	      if (saGetNodeAllowedCpus (node, cpus, sizeof (cpus))) /* we may only use a part of this node */
		args[nArgs++] = hprintf (h, "--physcpubind=%s", cpus) ;
	      else
		args[nArgs++] = hprintf (h, "--cpunodebind=%d", node) ;
	      args[nArgs++] = hprintf (h, "--membind=%d", node) ;
	    }

	  /* Binary and all original arguments.*/
	  args[nArgs++] = binary ;
	  for (int i = 1 ; i < argc ; i++)
	    args[nArgs++] = argv[i] ;

	  /* Prevent recursion.                */
	  args[nArgs++] = "--numactl" ;

	  /* Tell magic2  which device to use. */
	  if (ngpu > 0 && bestGpu >= 0)
	    {
	      args[nArgs++] = "--gpu_device" ;
	      args[nArgs++] = hprintf (h, "%d", bestGpu) ;
	    }
	  args[nArgs] = 0 ;

	  for (int i = 0 ; i < nArgs ; i++)
	    fprintf (stderr, "%s%s", i ? " " : "", args[i]) ;
	  fprintf (stderr, "\n") ;
	  fflush (stdout) ;
	  fflush (stderr) ;
	  execvp (args[0], (char * const *) args) ;

	  /* we only come here if execvp failed, continue without binding */
	  fprintf (stderr, "Warning: cannot launch %s, continue without it\n", args[0]) ;
	}
    }
#endif  /* __linux__ */
  /* This part will always execute */

  /************  debugging modules, ignore ****************/

  fprintf (stderr, "# ") ;
  for (int i = 0 ; i < argc ; i++)
    fprintf (stderr, " %s", argv[i]) ;
  fprintf (stderr, "\n") ;
  
  getCmdLineText (h, &argc, argv, "-o", &(p.outFileName)) ;

  p.gzi = getCmdLineBool (&argc, argv, "--gzi") ;   /* decompress input files (implicit for files named .gz) */
  p.gzo = getCmdLineBool (&argc, argv, "--gzo") ;   /* compress most output files */
  p.fasta = getCmdLineBool (&argc, argv, "--fasta");
  p.fastq = getCmdLineBool (&argc, argv, "--fastq");
  p.fastc = getCmdLineBool (&argc, argv, "--fastc");
  p.raw = getCmdLineBool (&argc, argv, "--raw");
  p.sra = getCmdLineBool (&argc, argv, "--sra");
  p.split_pairs = getCmdLineBool (&argc, argv, "--split_pairs") ;
  p.interleaved = getCmdLineBool (&argc, argv, "--interleaved") ;

  getCmdLineBool (&argc, argv, "--numactl") ; /* to consume --numactl if --debug is set  */
  getCmdLineFloat (&argc, argv, "--maxGB", &(p.maxSraGb));
  if (p.maxSraGb < 0)
    saUsage ("--maxGB parameter should be positive", argc, argv) ;

  if (getCmdLineText (h, &argc, argv, "--species", &species))
    {
      if (species && ! strcasecmp (species, "worm"))
	p.isWorm = TRUE ;
    }

  if ( getCmdLineBool (&argc, argv, "--checkDict"))
    {                                           /* check the dictionary lib */
      DICT *dict = dictHandleCreate (1024, p.h) ;
      ACEIN ai = aceInCreate ("myErrors1.txt", 0, h) ;
      int n = 0, nnn = 0 ;
      char *cp ;
      
      aceInSpecial (ai, "\n") ;
      while (aceInCard (ai))
	{
	  cp = aceInWord (ai) ;
	  if (! cp || ! *cp)
	    continue ;
	  if (!strncmp (cp, "nnE=", 4))
	    {
	      aceInStep (ai, '\t') ;
	      cp = aceInWord (ai) ;
	      if (! cp || ! *cp)
		continue ;
	    }
	  dictAdd (dict, cp, &n) ;
	  nnn++ ;
	}
      fprintf (stderr, "success: loaded %d words\n", nnn) ;
      
      exit (0) ;
    }

  /**************************  debugging modules, ignore *********************************/

  if ( getCmdLineInt (&argc, argv, "--checkSorter", &n))
    {                                           /* check the sorting algorithm */
      BigArray b, a = bigArrayHandleCreate (n, CW, 0) ;

      
      for (int i = 0 ; i < n ; i++)
	bigArray (a, i, CW).seed = ( !(n &0x1) ? (n - i)%7 :  (unsigned int)randint()) ;  

      b = bigArrayHandleCopy (a, 0) ;
      saSort (b, 1) ; /* hitReadOrder */
      
      for (int i = 0 ; i < 50 && i < n ; i++)
	printf("%d %d\n"
	       , bigArr (a,i, CW).seed
	       , bigArr (b,i, CW).seed
	       ) ;
      for (int i = 0 ; i < n-1 ; i++)
	if (bigArr (b,i, CW).seed > bigArr (b,i+1, CW).seed)
	  messcrash ("\nerror line %d\n", i) ;
      showHits (0) ;
      showHitsDo (0, 0) ;
      exit (0) ;
    }

  /**************************  another debugging module, ignore ***************************/
  
  if (getCmdLineInt (&argc, argv, "--makeTest", &n))
    {
      ACEOUT ao = 0 ;
      BigArray aa2 =0, aa = bigArrayHandleCreate (6, int, h) ;
      for (int i = 0 ; i < 6 ; i++)
	bigArray (aa, i, int) = i+1 ;
      bigArrayMapWrite (aa, "mapTest1") ; 
      aa2 = bigArrayMapRead ("mapTest1", int, TRUE, h) ;
      for (int i = 0 ; i < 6 ; i++)
	printf ("\t%d", bigArray (aa2, i, int)) ;
      printf ("\n") ;
      
      /* create a test fasta file with a known 16 mer every 1000 bases */
      ao = aceOutCreate (hprintf (h, "testR.%d", n),  ".fasta", 0, h) ;
      char dna[1000 *n + n] ;
      char w[27] ;
      int i, j, k ;
      char *bb = "atgc" ;
      for (i = k = 0 ; i < n ; i++)
	{
	  for (j = 0 ; j < 26 ; j++)
	    dna[k++] = w[j] = bb[randint () % 4] ;
	  w[26] = 0 ; w[15] = dna[k-11] = 'c' ;
	  aceOutf (ao, ">s.%d\n%s\n", i, w) ;
	  for (j = 0 ; j < 974 ; j++)
	    dna[k++] = bb[randint () % 3] ;
	}
      dna[k++] = 0 ;
      if (n == 1) dna[27] = 0 ; /* expect 10 genome words */
      ao = aceOutCreate (hprintf (h, "testG.%d", n),  ".fasta", 0, h) ;
      aceOutf (ao, ">g.%d\n%s\n", n, dna) ;
      ac_free (h) ;
      exit (0) ;
    }

  /***************** creation of a new target index  *************/
  /* The target index must exist or be created
   *
   * The seed length is only used when creating a new target index
   * otherwise it is inherited from the index
   * The maximal number of repeats of a seed in the targets is used at creation
   * but one is allowed  provide a smaller number when aligning
   * which would drop the index seeds with more repetitions 
   */
  
  p.seedLength = 0 ; /* default */
  if (getCmdLineInt (&argc, argv, "--seedLength", &(p.seedLength)))
    {
      if (p.seedLength < 8)
	messcrash ("\n parameter --seedlength %d must be at least 8, sorry\n", p.seedLength) ;
      else if (p.seedLength > 19)
	messcrash ("\n parameter --seedlength %d cannot excered 19, sorry\n", p.seedLength) ;
    }
  getCmdLineText (h, &argc, argv, "-x", &(p.indexName)) ;
  getCmdLineText (h, &argc, argv, "--index", &(p.indexName)) ;
  getCmdLineText (h, &argc, argv, "-t", &(p.tFileName)) ;
  getCmdLineText (h, &argc, argv, "-T", &(p.tConfigFileName)) ;
  p.createIndex = getCmdLineText (h, &argc, argv, "--createIndex", &(p.indexName)) ;
  
  p.noJump = getCmdLineBool (&argc, argv, "--noJump") ;
  
  getCmdLineInt (&argc, argv, "--gpu_device", &bestGpu) ;
#ifdef USE_GPU
  if (bestGpu >= 0)
     cudaSetDevice (bestGpu) ;
#endif
#ifdef USE_TORCH
  if (saTestTorch (bestGpu >= 0 ? bestGpu : 0))
    messcrash ("magic2_torch failed while testing the GPU") ;
#endif

  if (p.createIndex)
    {
      if (! p.tFileName && ! p.tConfigFileName)
	saUsage ("--createIndex requires providing a target parameter -t or -T", argc, argv) ;
      if ( p.tFileName &&  p.tConfigFileName)
	saUsage ("conflicting parameters -t and -T, both define the targets", argc, argv) ;
    }
  
  if (! p.indexName)
    saUsage ("missing parameter -x <indexName> or --createIndex <indexName> or missing indexName", argc, argv) ;

  /******************* sequence files to be analysed , not used if --createIndex *************/

  
  getCmdLineText (h, &argc, argv, "-i", &(p.inFileName)) ;
  {{ /* --srr SRR1,SRR2 is equivalent to -i SRR1,SRR2 */
      const char *srr = 0 ;
      if (getCmdLineText (h, &argc, argv, "--srr", &srr))
	{
	  if (p.inFileName)
	    saUsage ("conflicting parameters -i and --srr, both define the input files", argc, argv) ;
	  p.inFileName = srr ;
	}
    }}
  getCmdLineText (h, &argc, argv, "-I", &(p.inConfigFileName)) ;

  /* check that input files were provided */
  if (! p.createIndex && 
      ! p.inFileName && ! p.inConfigFileName)
    saUsage ("missing parameter -i, --srr or -I inputFileName(s)", argc, argv) ;
  if (p.inFileName && p.inConfigFileName)
    saUsage ("conflicting parameter -i and -I, both define the input files", argc, argv) ;

  /***************** requested analyses, not used if --createIndex *************/

  p.deduplicate = getCmdLineBool (&argc, argv, "--deduplicate") ;
  if (1)
    {
      const char *strand = 0 ;
      if (getCmdLineText (h, &argc, argv, "--strand", &strand) && ! (p.strand = saStrandFromName (strand)))
	saUsage ("parameter --strand should be one of: forward, reverse, unstranded", argc, argv) ;
    }
  p.isDna = getCmdLineBool (&argc, argv, "--DNA") ;
  p.isRna = getCmdLineBool (&argc, argv, "--RNA") ;
  p.justStats  = getCmdLineText (h, &argc, argv, "--justStats", 0) ;
  p.align = getCmdLineBool (&argc, argv, "--align") ;          /* left for back compatibility, over-ridden by --do_not_align */
  p.align = ! getCmdLineBool (&argc, argv, "--do_not_align") ; /* default is to align */
  p.ignoreIntronSeeds = getCmdLineBool (&argc, argv, "--ignoreIntronSeeds") ;

  p.useScratch = getCmdLineBool (&argc, argv, "--useScratch") ;
  p.useScratch = TRUE ;

  p.hitsFormat = TRUE ; /* default */
  p.introns = TRUE ; /* default */
  p.full = getCmdLineBool (&argc, argv, "--full") ;
  p.sam = getCmdLineBool (&argc, argv, "--sam") ;
  p.bam = getCmdLineBool (&argc, argv, "--bam") ;
  samStats = getCmdLineBool (&argc, argv, "--samStats") ;
  p.bigWig = getCmdLineBool (&argc, argv, "--bigWig") ;
  if (getCmdLineBool (&argc, argv, "--BF")) { p.bigWig = FALSE ; p.wigBF = TRUE ; }
  if (getCmdLineBool (&argc, argv, "--AZ")) { p.bigWig = FALSE ; p.wigAZ = TRUE ; }
  p.tabular = getCmdLineBool (&argc, argv, "--tabular") ;
  p.qualityFactors = getCmdLineBool (&argc, argv, "--quality_factors") ;
  p.keepReadNames = getCmdLineBool (&argc, argv, "--keepReadNames") ;
  if (p.sam || p.bam)
    {
      p.hitsFormat = FALSE ;
      p.exportSamSequence = TRUE ;
      if (p.qualityFactors)
	p.exportSamQuality = TRUE ;
    }
  /* we may wish both sam/bam and hits */
  /* we may cancel all the alignment files */
  if (getCmdLineBool (&argc, argv, "--hits"))
    p.hitsFormat = TRUE ;  /* keep previous value if not set */
  if (getCmdLineBool (&argc, argv, "--no_ali"))
    p.sam = p.bam = p.hitsFormat = p.exportSamQuality = p.exportSamSequence = p.tabular = p.introns = FALSE ;
  if (getCmdLineBool (&argc, argv, "--introns"))
    p.introns = TRUE ;  /* stay on previous value is not set */
  if (getCmdLineBool (&argc, argv, "--no_wiggle"))
    p.noWig = TRUE ;  /* create the wiggle is needed, but do not export them */
  p.sraCaching = getCmdLineBool (&argc, argv, "--sraCaching");   /* cache the files downlaoded from NCBI/SRA */
  if (p.sraCaching)
    {
      if (!filCreateDir("./SRA"))
	messcrash ("\nCannot create or cannot write in the SRA cache directory ./SRA") ;
    }
  else
    p.split_pairs = FALSE ;  /* do not reset p.fastq, it gives the format of the local files, the SRA parser ignores it if we do not cache */


  /* action options ***/
  p.peaks = getCmdLineBool (&argc, argv, "--peaks") ;
  p.wiggle = getCmdLineBool (&argc, argv, "--wiggles") ;
  p.wiggleEnds = getCmdLineBool (&argc, argv, "--wiggle_ends") ;
  if (p.full && ! p.createIndex)
    { /* must be set before we choose the format of the wiggles */
      p.align = TRUE ;
      p.wiggle = TRUE ; // implies geneCounts
      p.wiggleEnds = TRUE ;
      p.peaks = TRUE ;
      // p.bam = TRUE ;
    }
  if (p.wiggleEnds || p.peaks) /* they are derived from the wiggles */
    p.wiggle = TRUE ;
  if (getCmdLineBool (&argc, argv, "--genes") && ! p.wiggle)
    { /* the gene counts are derived from the wiggles, implied by --wiggles or --full */
      p.wiggle = TRUE ;
      p.noWig = TRUE ;  /* the user only wants the counts, do not export the wiggles */
    }
  p.wiggle_step = 0 ;  /* examples s=10, 5, 1, if not set by user the default is set in saConfigCheckTargetIndex  */
  getCmdLineInt (&argc, argv, "--wiggle_step", &(p.wiggle_step)) ;
  getCmdLineInt (&argc, argv, "--min_peak_coverage", &(p.min_peak_coverage)) ;
  if (p.wiggle)
    {
      if (p.bigWig)
	{
	  if (! isExecutableInPath ("wigToBigWig"))   /* see w1/utils.c */
	    {
	      fprintf (stderr, "FATAL ERROR: --bigWig needs wigToBigWig.\n"
		       "Please install this code (from UCSC) on your path"
		       "or remove the the option --bigWig"
		       "The coverage plots will then be exported in the older UCSC BF format, which is recognized by wigToBigWig"
		       ) ;
	      exit (1) ;
	    }
	}
      else if (! p.wigAZ)
	p.wigBF = TRUE ;
      else
	p.wigBF = FALSE ;
    }
  p.snps = getCmdLineBool (&argc, argv, "--snp") ;
  p.blink = getCmdLineBool (&argc, argv, "--blink") ;
  p.blinkLn = 8 ;
  getCmdLineInt (&argc, argv, "--blinkLn", &(p.blinkLn)) ;

  getCmdLineText (h, &argc, argv, "--adaptor1", &(p.rawAdaptor1R)) ;
  getCmdLineText (h, &argc, argv, "--adaptor2", &(p.rawAdaptor2R)) ;


  if (0) { p.sam = TRUE ; p.wiggle = TRUE ; p.wiggleEnds = FALSE ;}
  /*****************  sequence file names and their formats  ************************/
  
  p.runName = 0  ; /* default */

  /* force the sequence file formats,
   * in -I case it is better to provide the format run file by file in the third column of the iConfig file
   * but the best way is not to provide this parameter and let the the format be implied by the file names
          .fasta[.gz]
	  .fastq[.gz]
	  .fna[.gz]
	  .fa[.gz]
	  .fastc[.gz]
	  .sample_12.fasta[.gz]
	  .sample_12.fastq[.gz]
	  SRR*
   */
  
  /***************** run name  ***********/

  /* force the run name
   * in -I case it is better to provide the run name file by file in the second column of the tConfig file
   * several files can be associated to the same run
   */
  p.run = 0 ;
  getCmdLineText (h, &argc, argv, "-r", &(p.runName)) ;
  getCmdLineText (h, &argc, argv, "--run", &(p.runName)) ;
  if (p.runName)
    {
      if (! saSanitizeRunName (p.runName))
	{
	  fprintf (stderr, "--run \"%s\"  // a run name is used in file names, it should not contain spaces, slashes or special characters,\n please only use characters a-z A-Z 0-9 and . - _  and start with a letter or a digit\n", p.runName) ;
	  exit (1) ;
	}
    }

  
  /***************** method name, only used in some output files, convenient when optimizing parameters */
  
  getCmdLineText (h, &argc, argv, "--method", &(p.method)) ;
  
  /*****************  Optional technical parameters ************************/
  /*****************  number of parallel target indexes, only used when createIndex  ************************/

  NN = 16 ; /* default */
  getCmdLineInt (&argc, argv, "--NN", &(NN));
  if (NN != 1 && NN != 2 && NN != 4 && NN != 8 && NN != 16 && NN != 32 && NN != 64)
    messcrash ("The number of indexes NN=%d must be  a power of 2, say 1 2 4 8 ...", NN) ;
#ifdef USE_TORCH
  /* do not edit seedlength or NN if using magic2_torch */
  NN = 16 ; p.seedLength = 18 ;
#endif
  p.nIndex = NN ;
  
  /* harware check : the code can oly run on 64 bits machnes */
  if (sizeof (long unsigned int) != 8)
    messcrash ("The source code assumes that long unsigned ints use 64 bits not %d, sorry", 8 * sizeof (long unsigned int)) ;

  /***************** amount or parallelization **************************/

  int   nCPU      = saGetNodeCpus () ;       // immediate
  int   maxThreads = saGetMaxThreads () ;    // immediate

  if (maxThreads <= 0)
    maxThreads = 128 ;  /* UNIX  max on lmem12 machine */
  maxThreads /= 2 ;
  getCmdLineInt (&argc, argv, "--max_threads", &maxThreads) ;
  if (maxThreads < 24)
    maxThreads = 24 ;
  if (nCPU > maxThreads) /* happens on direct calls with --numactl on lmem12 */
    nCPU = maxThreads ;

  /* defaults */
  nAgents = 3 * nCPU/2 ; /* was 3 * nCPU / 2 ;   number of aligner agents */
  if (nAgents > maxThreads)
    nAgents = maxThreads / 2 ;
  p.nBlocks = 3 * nAgents/2 ; /* was 3 * nCPU / 2 ;  max number of BB blocks processed in parallel */
  
  if (! getCmdLineInt (&argc, argv, "--nAgents", &(nAgents)))
    getCmdLineInt (&argc, argv, "--nA", &(nAgents)) ;


  if (p.debug)      /* under debugger, it is more convenient to run with a single agent and a single block */
    p.nBlocks = 1 ; /* but we wish to be able to reset nBlocks even in debug mode */
  if (!getCmdLineInt (&argc, argv, "--nBlocks", &(p.nBlocks)))
    getCmdLineInt (&argc, argv, "--nB", &(p.nBlocks));
  if (nAgents < 1) nAgents = 1 ;     /* with zero agent the pipeline would wait for ever */
  if (p.nBlocks < 1) p.nBlocks = 1 ;
  if (p.nBlocks == 1)
    { nAgents = 1 ; }

  if (p.nBlocks == 1)
    maxThreads = 16 ;  /* if maxThreads == 8 and the single fasta file is split in 3 parts, the code stalls */
  if (p.createIndex)
    { nAgents = 1 ; maxThreads = 1 ; p.nBlocks = 1 ; }

  /****************** stepping when constructing sequence seeds ********************/
  p.iStep = 0 ;   /* read default = tStep/2 set in  saConfigCheckTargetIndex */
  p.tStep = 0 ;   /* default 2 or 4 set in createIndex or read in existing index */
  if (p.createIndex)
    {
      getCmdLineInt (&argc, argv, "--step", &(p.tStep)) ;
      if (p.tStep & 0x1 ) p.tStep++ ; /* impose an even number so that default iStep=tStep/2 divides tStep */
    }
  else
    getCmdLineInt (&argc, argv, "--step", &(p.iStep)) ;

  getCmdLineLong (&argc, argv, "--nRawReads", &(p.nRawReads)) ;
  getCmdLineLong (&argc, argv, "--nRawBases", &(p.nRawBases)) ;

  /*****************  Aligner filters  ************************/

  p.minLength = -20 ;  /* use a negative default to differentiate from a user's values */
  p.minEntropy = -20 ;
  getCmdLineInt (&argc, argv, "--minReadLength", &(p.minLength)) ;
  p.userMinLength = p.minLength ;
  getCmdLineInt (&argc, argv, "--minEntropy", &(p.minEntropy)) ;

  p.minAli = p.minAliPerCent = p.minScore = -1 ;
  p.errMax = ERRMAXMAX ; /* on negative values, extendHits stops on first error */
  p.errRateMax = 12 ;
  p.OVLN = 30 ;
  p.splice = TRUE ;
  if (getCmdLineBool (&argc, argv, "--no_splice"))
    p.splice = FALSE ;
  p.errCost = 4 ; /* was 4 */
  getCmdLineInt (&argc, argv, "--errCost", &(p.userErrCost)) ;
  getCmdLineInt (&argc, argv, "--errMax", &(p.errMax)) ;
  getCmdLineInt (&argc, argv, "--minScore", &(p.minScore)) ;
  getCmdLineInt (&argc, argv, "--minAli", &(p.minAli)) ;
  getCmdLineInt (&argc, argv, "--minAliPerCent", &(p.minAliPerCent)) ;
  if (getCmdLineInt (&argc, argv, "--shortMinAli", &(p.shortMinAli)) && p.shortMinAli < SHORTREADMIN)
    messcrash ("\n parameter --shortMinAli %d must be at least %d, sorry\n", p.shortMinAli, SHORTREADMIN) ;
  getCmdLineInt (&argc, argv, "--errRateMax", &(p.errRateMax)) ;
  getCmdLineInt (&argc, argv, "--maxTargetRepeats", &p.maxTargetRepeats) ;
  getCmdLineInt (&argc, argv, "--jump5read1", &(p.jump5read1)) ;
  getCmdLineInt (&argc, argv, "--jump5read2", &(p.jump5read2)) ;
  //  getCmdLineInt (&argc, argv, "--makeFastc", &(p.makeFastc)) ;
  p.maxIntron = 1000000 ;
  getCmdLineInt (&argc, argv, "--maxIntron", &(p.maxIntron)) ;

  if (p.userErrCost) p.errCost = p.userErrCost ;
  if (p.minScore < 0) p.minScore = 0 ;
  if (p.minAliPerCent < 0) p.minAliPerCent = 0 ;
  if (p.minAli < p.minScore) p.minAli = p.minScore ;
  if (p.errMax == 0)
    aceDnaSetPaddedJumper (TRUE) ; /* No indel, use if maxError = 0 */
 
  p.BMAX = 3 ;
  getCmdLineInt (&argc, argv, "--bMax", &(p.BMAX)) ;
  if (p.BMAX < 1) p.BMAX = 1 ;
  if (p.BMAX > 1024) p.BMAX = 1024 ;

 
  /*****************  Check tat all parameters have been parsed *******************/
  if (argc > 1)
    saUsage (0, argc, argv) ;

  showAli (0) ; /* for compiler happiness */

  /****************** Check the existence of all file names ****************************************/ 

  /* check that the index directory is accessible */
  saConfigIsIndexAccessible (&p) ;

  /* check that the output directoy is writable */
  saConfigIsOutDirWritable (&p) ;   
  oligoEntropy (0, 0, 0) ; /* inialize the logs */
  
  /*****************  Start working ***********************************************/
  t0 = timeNow () ;
  fprintf (stderr, "##################### %s: Start\t", timeBufShowNow (tBuf0)) ;
  fprintf (stderr, "\t\tnCPU=%d nA=%d nB=%d nT=%d\n", nCPU, nAgents, p.nBlocks, maxThreads) ;

  cpuStats = arrayHandleCreate (1024, CpuSTAT, h) ;
  p.runStats = arrayHandleCreate (1024, RunSTAT, h) ;
  runErrors = arrayHandleCreate (1024, Array, h) ;

  /* each run own n files, n lanes (cumulated) and lanesDone */
  runFilesI = arrayHandleCreate (8, int, h) ;
  runLanesI = arrayHandleCreate (8, int, h) ;
  runLanesDoneI = arrayHandleCreate (8, int, h) ;

  p.runLanes = arrayHandleCreate (8, atomic_int, h) ;
  p.runDict = dictHandleCreate (16, p.h) ;
  p.targetClassDict = dictHandleCreate (16, p.h) ;

  dictAdd (p.targetClassDict, "rRNA", 0) ;
  dictAdd (p.targetClassDict, "Mitochondria", 0) ;
  dictAdd (p.targetClassDict, "Chloroplast", 0) ;
  dictAdd (p.targetClassDict, "Genome", 0) ;
  dictAdd (p.targetClassDict, "Transcripts", 0) ;
  dictAdd (p.targetClassDict, "ERCC", 0) ;
  dictAdd (p.targetClassDict, "Bacteria", 0) ;
  dictAdd (p.targetClassDict, "Virus", 0) ;

  if (p.sam || p.bam) p.bamHandle  = ac_new_handle () ;

  /*******************  makeFastc ********************************************/

  if (1) // p.makeFastc
    {


    }

  /*******************  create the index ********************************************/

  p.tArray = saTargetParseConfig (&p) ;
  if (p.createIndex)
    { /* The human genome index consumes around 18 Gigabytes of RAM */
      if (p.maxTargetRepeats <= 0)
	p.maxTargetRepeats = 81 ;  /* was 81  31 12 */

      saTargetIndexCreate (&p) ;
      nTargets = p.bbG.dnas ? arrayMax (p.bbG.dnas) - 1 : 0 ;
      goto done ;
    }

  /*******************  otherwise verify the existence of the indexes ********************/
  
  p.nIndex = NN = saConfigCheckTargetIndex (&p) ;
  saTargetClassBonusRead (&p) ;  /* use the bonus chosen by the index constructor */
  if (p.minLength < p.seedLength) p.minLength = p.seedLength ;


#ifdef USE_TORCH
  bestGpu = 0 ;
  p.torch = saTorchNew(bestGpu, p.seedLength, p.nIndex) ;
  p.nGpu = 1 ;
  if (p.torch)
    {
      p.gpu = TRUE ;
      for (int g = 0 ; g < 16 ; g++)
	pthread_mutex_init (&torchMutex[g], NULL) ;
    }
#endif


  /* check the existence of the input sequence files */
  inArray = saConfigGetRuns (&p, p.runStats, &nRunsToDo) ;
  if (! arrayMax (inArray))
    messcrash ("\nFATAL ERROR Sorry, on the command line {-i] [-I] there was no file to be analyzed") ;
  n = dictMax (p.runDict) + 1 ;
  
  /******************** launch the multiprocessing ***************************************/

  wego_max_threads (maxThreads) ;
  channelDepth = 2 ;
  int nSources = 0 ;
  if (1)
    {
      /* Create the communication channels */
      p.fpChan = channelCreate (4096, RC, p.h) ; /* this chan must be deep enough to accept all file names at once */
      channelDebug (p.fpChan, debug, "fpChan") ;
      p.npChan = channelCreate (4096, SLS, p.h) ; /* this chan nust be deep enough to accept all file names at once */
      channelDebug (p.npChan, debug, "npChan") ;
      p.gmChan = channelCreate (1, BB, p.h) ;
      channelDebug (p.gmChan, debug, "gmChan") ;
      p.plChan = channelCreate (3, BB, p.h) ;
      channelDebug (p.plChan, debug, "plChan") ;
      p.lcChan = channelCreate (channelDepth, BB, p.h) ;
      channelDebug (p.lcChan, debug, "lcChan") ;
      p.aeChan = channelCreate (channelDepth, BB, p.h) ;
      channelDebug (p.aeChan, debug, "aeChan") ;
      p.doneChan = channelCreate (channelDepth, BB, p.h) ;
      channelDebug (p.doneChan, debug, "doneChan") ;
      
      
      /* create the agents using  "wego_go()"
       *   Their execution is  triggered by their in-channels
       *   They export processed BB data-blocks on their out-channel
       *   They exit when their in-channel closes
       *
       * a non-writable COPY of p is passed to each agent
       * this allows to pass agent specific parameters
       * like p.agent : the identifier of an instance of the agent
       */
      
      /* The genome parsers start immediately */
      p.agent = nAgents ;
      p.bbG.gpu_idx = 0 ;
      wego_go (saTargetIndexGenomeParser, &p, PP) ;
      /* The load regulator maintains --nB data-blocks in the pipeline */
      wego_go (loadRegulator, &p, PP) ;
      
      /* Start the processing of the sequence files */
      p.nFiles = arrayMax (inArray) ; /* number of files to be processed */
      /* n Files must be processed
       * The readParsers will emit for each file, in parallel, n BB blocks
       * The number is passed to the npChan
       */
      /* Read preprocessing agents, they do not require the genome */
      nSources = 0 ;
      for (int i = 0 ; i < p.nFiles && i < nAgents && i < 10 ; i++)
	nSources++ ;
      channelAddSources (p.plChan, nSources) ;
      for (int i = 0 ; i < nSources ; i++)
	{
	  fprintf (stderr, "Launch readParser %d\n", i) ;
	  p.agent = i ;
	  wego_go (readParser, &p, PP) ;
	}
      
      /* Load the fpChan, triggering the readParsers
       * and recursively the whole pipeline
       */
      for (int k = 0 ; k < p.nFiles ; k++)
	{  /* a single run may own several files */
	  RC *rc = arrayp (inArray, k, RC) ;
	  array (runFilesI, rc->run, int)++ ;
	  array (p.runLanes, rc->run, atomic_int) ;  /* resize */
	}
      for (int k = 0 ; k < p.nFiles ; k++)
	{
	  RC *rc = arrayp (inArray, k, RC) ;
	  array (runErrors, rc->run, Array) = arrayHandleCreate (32, int, p.h) ;
	  
	  channelPut (p.fpChan, rc, RC) ;
	}
      channelClose (p.fpChan) ;
      
      /* wait untill the genome is ready */
      channelGet (p.gmChan, &p.bbG, BB) ;
      p.genomeLength = p.bbG.genomeLength ;
      nTargets = p.bbG.dnas ? arrayMax (p.bbG.dnas) - 1 : 0 ; /* count now, the genome is released before the end */

      
      if (! p.bbG.cwsN[0] && ! p.bbG.gpu_idx)
	messcrash ("matchSeeds received no target words") ;
      saGffBinaryParser (&p) ;
      p.targetClasses = halloc (arrayMax (p.bbG.dnas) + 1, p.h) ;
      for (int ii = 1 ; ii < arrayMax (p.bbG.dnas) ; ii++)
	{ /* class of each target, cumulated lengths of the long and short targets */
	  Array dna = arr (p.bbG.dnas, ii, Array) ;
	  p.targetClasses[ii] = *(const unsigned char *) dictName (p.bbG.dict, ii) ;
	  if (ii < p.bbG.lastBigSeq)
	    p.longLength += dna ? arrayMax (dna) : 0 ;
	  else
	    p.shortLength += dna ? arrayMax (dna) : 0 ;
	}
      saShortInit (&p) ;
      /* map the reads to the genome in parallel */

      /* first we register the topology of our workflow (pass == 0)
       * then we launch (pass == 1)
       * otherwise the first agent which finishes could close the out channel
       */
       
      for (int pass = 0 ; pass < 2 ; pass++)
	for (int i = 0 ; i < nAgents && i < p.nBlocks ; i++)
	  {
	    p.agent = i ;

	  if (pass)
	    wego_go (wholeWork, &p, PP) ;
	  else
	    channelAddSources (p.aeChan, 1) ;
		  
	  if ((! p.sam && ! p.bam && ! p.tabular) || !i) 
	    { /* only 1 export agent in sam or tabular case, since there is a single file per run */
	      if (pass)
		wego_go (export, &p, PP) ;
	      else
		channelAddSources (p.doneChan, 1) ;
	    }
	}
    }
  
  if (0 && p.wiggle)
    saWiggleInit (&p, nAgents) ;
  {{
      int n = sizeof(float) * (1+dictMax (p.runDict)) ;
      p.runStranding = halloc (n, p.h) ;
      memset (p.runStranding, 0, n) ;
    }}
  p.confirmedSLs  = arrayHandleCreate (1000, SLS, p.h) ;
  p.confirmedPolyAs  = arrayHandleCreate (1000, POLYA, p.h) ;
  p.confirmedIntrons  = arrayHandleCreate (1000, INTRON, p.h) ;
  p.doubleIntrons  = arrayHandleCreate (1000, DOUBLEINTRON, p.h) ;
  int chromMax = p.bbG.lastBigSeq ;  /* there is no wiggle for the short targets */
  int runMax = dictMax (p.runDict) + 2 ;
  p.wiggles = 0 ;
  p.wigglesL = 0 ;
  p.wigglesR = 0 ;
  p.wigglesP = 0 ;
  p.wigglesNU = 0 ;
  p.scratches = 0 ;
  p.scratchesL = 0 ;
  p.scratchesR = 0 ;
  p.scratchesP = 0 ;
  p.scratchesNU = 0 ;
  if (p.wiggle)
    {
      if (p.useScratch) 
	{
	  p.scratches = arrayHandleCreate (2 * chromMax * runMax, Array, h) ;
	  array (p.scratches, 2 * chromMax * runMax - 1, SCR) = 0 ; /* initialize */
	  p.scratchesP = arrayHandleCreate (2 * chromMax * runMax, Array, h) ;
	  array (p.scratchesP, 2 * chromMax * runMax - 1, SCR) = 0 ; /* initialize */
	  p.scratchesNU = arrayHandleCreate (2 * chromMax * runMax, Array, h) ;
	  array (p.scratchesNU, 2 * chromMax * runMax - 1, SCR) = 0 ; /* initialize */
	}
      else
	{
	  p.wiggles = arrayHandleCreate (2 * chromMax * runMax, BigArray, h) ;
	  array (p.wiggles, 2 * chromMax * runMax - 1, BigArray) = 0 ; /* initialize */
	  p.wigglesP = arrayHandleCreate (2 * chromMax * runMax, BigArray, h) ;
	  array (p.wigglesP, 2 * chromMax * runMax - 1, BigArray) = 0 ; /* initialize */
	  p.wigglesNU = arrayHandleCreate (2 * chromMax * runMax, BigArray, h) ;
	  array (p.wigglesNU, 2 * chromMax * runMax - 1, BigArray) = 0 ; /* initialize */
	}
    }
  if (p.wiggleEnds)
    {
      if (p.useScratch)
	{

	  p.scratchesL = arrayHandleCreate (2 * chromMax * runMax, Array, h) ;
	  p.scratchesR = arrayHandleCreate (2 * chromMax * runMax, Array, h) ;
	  array (p.scratchesL, 2 * chromMax * runMax - 1, SCR) = 0 ; /* initialize */
	  array (p.scratchesR, 2 * chromMax * runMax - 1, SCR) = 0 ; /* initialize */
	}
      else
	{
	  p.wigglesL = arrayHandleCreate (2 * chromMax * runMax, BigArray, h) ;
	  p.wigglesR = arrayHandleCreate (2 * chromMax * runMax, BigArray, h) ;
	  array (p.wigglesL, 2 * chromMax * runMax - 1, BigArray) = 0 ; /* initialize */
	  array (p.wigglesR, 2 * chromMax * runMax - 1, BigArray) = 0 ; /* initialize */
	}
    }

  int nDone = 0 ;

  while (channelGet (p.doneChan, &bb, BB))
    {
      long int n = (bb.hits ? bigArrayMax (bb.hits) : 0) ;
      if (bb.isGenome && p.bbG.cwsN)
	{
	  saCpuStatCumulate (cpuStats, p.bbG.cpuStats) ;
	  for (int k = 0 ; k < NN ; k++)
	    {
	      if (p.bbG.cwsN) { bigArrayDestroy (p.bbG.cwsN[k]) ; p.bbG.cwsN[k] = 0 ; }
	    }
	  ac_free (p.bbG.cwsN) ;
	  continue ;
	}
      if (p.debug) printf ("%s:Block done\n", timeBufShowNow (tBuf)) ;
      if (p.debug) printf ("Found %ld hits\n", n) ; 
      p.gpu += bb.gpu ;
      skips0 += bb.skips0 ;
      skips1 += bb.skips1 ;
      skips2 += bb.skips2 ;
      skips3 += bb.skips3 ;
      skips4 += bb.skips4 ;
      skipsFound += bb.skipsFound ;
      skipsNotFound += bb.skipsNotFound ;

      nHits += n ;
      nSeqs += bb.nSeqs ;
      nBaseAligned += bb.length ;
      nerr += bb.nerr ;
      nAli += bb.nAli ;
      aliDa += bb.aliDa ;
      aliDx += bb.aliDx ;
      if (bb.cpuStats)
	saCpuStatCumulate (cpuStats, bb.cpuStats) ;
	
      if (bb.run)
	{
	  RunSTAT *rc = arrp (p.runStats, bb.run, RunSTAT) ;

	  if (! rc->h)
	    rc->h = ac_new_handle () ;
	  saPolyAsCumulate (rc, &bb) ;
	  saSLsCumulate (rc, &bb) ;
	  saIntronsCumulate (rc, &bb) ;
	  saDoubleIntronsCumulate (rc, &bb) ;
	  
	  saRunStatsCumulate (0, &p, &bb) ;
	  saRunStatsCumulate (bb.run, &p, &bb) ;

	  runErrorsCumulate (0, runErrors, bb.errors) ;
	  runErrorsCumulate (bb.run, runErrors, bb.errors) ;

	  if (p.wiggle) saWiggleCumulate (&p, &bb) ;
	  saShortCumulate (&p, &bb) ;
	}

      SLS sls ;

      /* release block  memory */
      if (bb.dnas)
	{
	  Array dna = 0 ;
	  int iMax = arrayMax (bb.dnas) ;
	  for (int i = 1 ; i < iMax ; i++)
	    {  /* the dna array points into the memory globalDna array */
	      dna = arr (bb.dnas, i, Array) ;
	      if (dna && dna->lock)
		{
		  dna->base = 0 ;
		  arrayUnlock (dna) ;
		  arr (bb.dnas, i, Array) = 0 ;
		}
	    }
	}
      if (bb.quals)
	{
	  Array qual = 0 ;
	  int iMax = arrayMax (bb.quals) ;
	  for (int i = 1 ; i < iMax ; i++)
	    { 
	      qual = arr (bb.quals, i, Array) ;
	      if (arrayExists (qual))
		ac_free (qual) ;
	      arr (bb.quals, i, Array) = 0 ;
	    }
	}
      if (bb.run)
	{
	  int ns = 0 ;
	  char tBuf[25], tBuf2[25] ;
	  bb.stop = timeNow () ;
	  timeDiffSecs (bb.start, bb.stop, &ns) ;
	  if (0)
	    fprintf (stderr, "%s: agent %d run %d / slice %d done (%d/%d)  start %s elapsed %d s, nSeqs %ld nBases %.3g errCost %d strategy %d\n"
		     ,  timeBufShowNow (tBuf), bb.readerAgent, bb.run, bb.lane, ++nDone, -1, timeShow (bb.start, tBuf2, 25), ns, bb.nSeqs, (double)bb.length, bb.errCost, bb.isRna) ; 

	  while (channelTryGet (p.npChan, &sls, SLS) > 0)
	    {
	      array (runFilesI, sls.run, int)-- ;
	      array (runLanesI, sls.run, int) += sls.n ;
	    }
	  
	  array (runLanesDoneI, bb.run, int)++ ;
	  if (array (runFilesI, bb.run, int) == 0 &&
	      array (runLanesI, bb.run, int) == array (runLanesDoneI, bb.run, int)
	      )
	    {
	      char tBuf[25] ;
	      fprintf (stderr, "=== %s: run %s done\n",
		       timeBufShowNow (tBuf), dictName (p.runDict, bb.run)) ;

	      nRunsDone++ ;
	      if (nRunsDone == nRunsToDo)
		releaseGenomeIndex (&p) ;

	      if (p.align)
		reportRunErrors (&p, bb.run, p.runStats, runErrors) ;
	      saShortExport (&p, bb.run) ;

	      /* here we should export the wiggles of this run
	       * and all large tables
	       * and append to runStats.tsf
	       * and free all run memory
	       */
	      if (0)
		{
		  saSLsExport (&p, bb.run) ;
		  saPolyAsExport (&p, bb.run) ;
		  if (p.introns)
		    {
		      saIntronsExport (&p, bb.run) ; /* before wiggleExport to restrand the gene expression */ 
		      saDoubleIntronsExport (&p, bb.run) ;
		    }
		  
		  GeneCounts gcs = {0} ;
		  if (p.wiggle)
		    gcs = saWiggleExport (&p) ;
		  
		  saRunStatExport (&p, bb.run, gcs) ; /* must come afer PolyAsExport and IntronsExport */
		  
		  RunSTAT *rc = arrp (p.runStats, bb.run, RunSTAT) ;
		  ac_free (rc->h) ;
		}
	    }
	}
      ac_free (bb.h) ;
    }
  
  for (int run = 1 ; run <= dictMax (p.runDict) ; run++)
    saShortExport (&p, run) ; /* does nothing if this run is already exported */

  if (p.wiggle)
    saWiggleInit (&p, nAgents) ;
  if (1)
    {
      GeneCounts gcs = {0} ;
      if (p.wiggle)
	gcs = saWiggleExport (&p) ;
      for (int run = 1 ; run < arrayMax (p.runStats) ; run++)
	{
	  RunSTAT *rc = arrp (p.runStats, run, RunSTAT) ;
	  saSLsExport (&p, run) ;
	  saPolyAsExport (&p, run) ;
	  if (p.introns)
	    {
	      saIntronsExport (&p, run) ; /* before wiggleExport to restrand the gene expression */ 
	      saDoubleIntronsExport (&p, run) ;
	    }	  
	  saRunStatExport (&p, run, gcs) ; /* must come afer PolyAsExport and IntronsExport */
	  if (samStats && run == 1)
	    s2gSamStatsExports (&p, p.runStats) ;
	  ac_free (rc->h) ;
	}
    }
  
  if (p.debug) saCpuStatExport (&p, cpuStats) ;
  
  wego_log ("Done") ;
  wego_flush () ; /* flush the wego logs to stderr */

 done:

  if (1)
    {
      int ns = 0 ;
      printf ("%s: Program start\n",  tBuf0) ;
      t1 = timeNow () ;

      timeDiffSecs (t0, t1, &ns) ;
      printf ("%s: Program end elapsed %d s\n",  timeBufShowNow (tBuf), ns) ; 
    }

  printf ("\tTarget %d sequences %ld bases\n", nTargets, p.bbG.length) ;
  if (1 || p.debug) printf ("Skips: 0=%ld, %d=%ld, %d=%ld, %d=%ld, %d=%ld, found=%ld, notFound=%ld\n",
			    skips0, step1, skips1, step2, skips2, step3, skips3, step4, skips4, skipsFound, skipsNotFound);
  if (1 || p.debug) printf ("SeedLength %d, tStep=%d, iStep=%d, wigStep=%d, maxTargetRepeats read/target=%d/%d, nCPU=%d nAgents=%d nBlocks=%d NN=%d BMAX=%d\n"
			    , p.seedLength, p.tStep, p.iStep, p.wiggle_step
			    , p.maxTargetRepeats, p.tMaxTargetRepeats
			    , nCPU
			    , nAgents, p.nBlocks, NN, p.BMAX
			    ) ;
  if (p.gpu) printf ("GPU called %d times\n", p.gpu) ;
  if (arrayMax (p.runStats))
    reportRunStats (&p, p.runStats) ;

  if (p.bam) ac_free (p.bamHandle) ;
  /* release memory */
  if (0 && p.bbG.dnas) /* now done earlier in releaseMemory () */
    {
      Array dna = 0 ;
      int iMax = arrayMax (p.bbG.dnas) ;
      for (int i = 1 ; i < iMax ; i++)
	{  /* the dna array points into the memory mapped globalTargetDna array */
	  dna = arr (p.bbG.dnas, i, Array) ;
	  if (dna->lock)
	    {
	      dna->base = 0 ;
	      arrayUnlock (dna) ;
	    }
	} 
      if (1) /* use valgrind if double freed errors occur */
	ac_free (p.bbG.h) ;
    }
  /* wego_log is the thread-safe way to pass messages to stderr */

  saRunParDestroy () ;
  oligoEntropy (0, -999999, 0) ;
  fflush (stdout)  ;
  fflush (stderr)  ;
  if (p.debug)   ac_free (h) ; /* blocks on channel cond destroy */
  return 0 ;
}

/**************************************************************/
/**************************************************************/
/**************************************************************/
