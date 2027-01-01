/*
 * sa.align.c

 * This module is part of the sortalign package
 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH
 * Created April 18, 2025

 * This code is public.

 * This module extends seed hits to full alignments
 */

/* #define ARRAY_CHECK */

#include "sa.h"
#define MINNEWEXON 8  /* minimal entropy of the new bases on each side of a novel intron, i.e. at least 11 bases */
#define MAXJUMP 3
#define MAXJUMP2 8

#ifdef USE_GPU
#include "sa.gpusort.h"
#endif

/**************************************************************/
/**************************************************************/
/* a0 = a1 - x1 is the putative position of base 1 of the read 
 * It also works for the negative strand (a1 < 0, x1 > 0).
 */
static int countChromOrder (const void *va, const void *vb)
{
  const COUNTCHROM *up = va ;
  const COUNTCHROM *vp = vb ;
  int n ;
  n = up->weight - vp->weight ; if (n) return -n ;
  n= up->seeds - vp->seeds ; if (n) return -n ;
  n= up->chrom - vp->chrom ; if (n) return n ;
  n= up->a1 < up->a2 ? 1 : -1 ;
  
  return n ;
} /* countChromOrder */

/**************************************************************/

int saAlignOrder (const void *va, const void *vb)
{
  const ALIGN *up = va ;
  const ALIGN *vp = vb ;
  int n ;
  n = up->read - vp->read ; if (n) return n ;
  n = up->chainScore - vp->chainScore ; if (n) return -n ;
  n = up->chain - vp->chain ; if (n) return n ;
  n = up->chrom - vp->chrom ; if (n) return n ;
  n = up->x1 - vp->x1  ; if (n) return n ;
  n = up->x2 - vp->x2  ; if (n) return -n ;
  n = up->nErr - vp->nErr ; if (n) return n ;
  n = up->a1 - vp->a1  ; if (n) return n ;
  n = up->a2 - vp->a2  ; if (n) return n ;
  n = up->nTargetRepeats - vp->nTargetRepeats ; if (n) return 1 ;
  return 0 ;
} /* saAlignOrder */

/**************************************************************/

static int intronHitOrder (const void *va, const void *vb)
{
  const INTRONHIT *up = va ;
  const INTRONHIT *vp = vb ;
  int n ;
  n = up->read - vp->read ; if (n) return n ;
  n = up->chrom - vp->chrom ; if (n) return n ;
  n = up->x1 - vp->x1  ; if (n) return n ;
  n = up->x2 - vp->x2  ; if (n) return -n ;
  n = up->a1 - vp->a1  ; if (n) return n ;
  n = up->a2 - vp->a2  ; if (n) return n ;
  return 0 ;
} /* intronHitOrder */

/**************************************************************/

int saRafiaOrder (const void *va, const void *vb)
{
  const ALIGN *up = va ;
  const ALIGN *vp = vb ;
  int n ;
  n = up->read - vp->read ; if (n) return n ;
  n = up->chrom - vp->chrom ; if (n) return n ;
  n = (up->chainA1 - up->chainX1) - (vp->chainA1 - vp->chainX1)  ; if (n) return n ;
  n = up->chainX1 - vp->chainX1  ; if (n) return n ;
  n = up->chainX2 - vp->chainX2  ; if (n) return n ;
  n = up->x1 - vp->x1  ; if (n) return n ;
  n = up->x2 - vp->x2  ; if (n) return -n ;
  n = up->chain - vp->chain ; if (n) return n ;
  n = up->a1 - vp->a1  ; if (n) return n ;
  n = up->a2 - vp->a2  ; if (n) return n ;
  n = up->chainScore - vp->chainScore ; if (n) return -n ;
  n = up->nErr - vp->nErr ; if (n) return n ;
  n = up->nTargetRepeats - vp->nTargetRepeats ; if (n) return 1 ;
  return 0 ;
} /* saRafiaOrder */

/**************************************************************/
/* a0 = a1 - x1 is the putative position of base 1 of the read 
 * It also works for the negative strand (a1 < 0, x1 > 0).
 */
static int hitReadPosOrder (const void *va, const void *vb)
{
  const HIT *up = va ;
  const HIT *vp = vb ;
  int n, n1, n2 ;

  n = ((up->read > vp->read) - (up->read < vp->read)) ; if (n) return n ;
  n = ((up->chrom > vp->chrom) - (up->chrom < vp->chrom)) ; if (n) return n ; 
  n = ((up->x1 > vp->x1) - (up->x1 < vp->x1)) ; if (n) return n ;
  n1 = up->a1 + (up->x1 >> NSHIFTEDTARGETREPEATBITS) ;
  n2 = vp->a1 + (vp->x1 >> NSHIFTEDTARGETREPEATBITS) ;
  n = n1 - n2 ;
  return n ;
} /* hitReadPosOrder */

/**************************************************************/

static void showCountChroms (Array countChroms)
{
  int ii, iMax = countChroms ? arrayMax (countChroms) : 0 ;
  for (ii = 0 ; ii < iMax && ii < 3000 ; ii++)
    {
      COUNTCHROM *zp = arrp (countChroms, ii, COUNTCHROM) ;
      if (zp->chrom)
	printf (".. %d:  weight=%.2f\tseeds=%d\t1:%d/2:%d/4:%d/8:%d/16:%d/32:%d\tindex %d %d\tchrom=%d\tpos=%u %u\tda=%u\tx= %u %u\n"
		, ii, zp->weight, zp->seeds
		, zp->seed1
		, zp->seed2
		, zp->seed4
		, zp->seed8
		, zp->seed16
		, zp->seed32
		, zp->i1, zp->i2
		, zp->chrom
		, zp->a1, zp->a2
		, zp->a2 > zp->a1 ? zp->a2 - zp->a1 : zp->a1 - zp->a2
		, zp->x1, zp->x2
		) ;
    }
} /* showCountChroms */

/**************************************************************/

static void alignCheckSize (BB *bb, Array aa)
{
  int ii, iMax = arrayMax (aa) ;
  int nD, nI ;
  if (1) return ;
  for (ii = 0 ; ii < iMax ; ii++)
    {
      ALIGN *up = arrp (aa, ii, ALIGN) ;
      int dx = up->x2 - up->x1 + 1 ;
      int da = up->a2 - up->a1 + 1 ;
      nD = nI = 0 ;
      
      if (up->errors)
	{
	  int jj, jMax = arrayMax (up->errors) ;
	  for (jj = 0 ; jj < jMax ; jj++)
	    {
	      A_ERR *ep = arrp (up->errors, jj, A_ERR) ;
	      if (ep->iShort + 1 >= up->x1 &&  ep->iShort + 1 <= up->x2)
		switch (ep->type)
		  {
		  case TROU: nD += 1 ; break ;
		  case TROU_DOUBLE: nD += 2 ; break ;
		  case TROU_TRIPLE: nD += 3 ; break ;
		  case INSERTION: nI += 1 ; break ;
		  case INSERTION_DOUBLE: nI += 2 ; break ;
		  case INSERTION_TRIPLE: nI += 3 ; break ;
		  default: break ;
		  }
	    }
	}
      if (1 && (da + nI != dx + nD))
	messcrash ("\nRead %s dx=%d da=%d nI=%d nD=%d dA+nI-dx-nD=%d a=%d/%d x=%d/%d\n"
		   , dictName (bb->dict, up->read >> 1)
		   , dx, da, nI, nD, da+nI-dx-nD
		   , up->a1, up->a2, up->x1, up->x2
		   ) ;
    }
  return ;
} /* alignCheckSize */

/**************************************************************/
/* merge align->errors into bb->errors */
/* sorry, we use this extremelly obfuscated way to encode the errors
 * rather than a simple clear utilisation of vp->type + actual bases
 * just to maintain a small max value for the variable type.
 * The intention is to help the CPU cache by maintaining a very small aa array
 *
 * There is also a complex way to choose the strand
 * If we use paired end sequencing, we want to switch the strand of read2
 * In addition, if we sequence RNA (as opposed to DNA) and
 * we map antistrand to a known gene, we flip read1 and again read2
 */
static void mergeErrors (Array aa, Array bb, unsigned int flip)
{
  int i, iMax = arrayMax (bb) ;
  A_ERR *vp = 0 ;

  if (iMax)
    for (i = 0, vp =arrp (bb, 0, A_ERR) ; i < iMax ; i++, vp++)
      {
	int type = 0 ;
	switch (vp->type)
	  {
	  case ERREUR : /* use 4 right bits type < 15 */
	    switch (vp->baseLong)
	      {
	      case A_: break ;
	      case T_: type = 0xc ;break ;
	      case G_: type = 0x4 ; break ;
	      case C_: type = 0x8 ; break ;
	      }
	    switch (vp->baseShort)
	      {
	      case A_: break ;
	      case T_: type |= 0x3 ;break ;
	      case G_: type |= 0x1 ; break ;
	      case C_: type |= 0x2 ; break ;
	      }
	    type = 0xf & (type ^ flip) ; /* flip the last 4 bits : A<->T   G<->C */
	    break ;
	  case INSERTION:
	    switch (vp->baseShort)
	      {
	      case A_: type = 0x0 ; break ;
	      case T_: type = 0x3 ; break ;
	      case G_: type = 0x1 ; break ;
	      case C_: type = 0x2 ; break ;
	      }
	    type = 0x3 & (type ^ flip) ; /* flip the last 4 bits : A<->T   G<->C */
	    type |= 0x10 ;
	    break ;
	  case TROU:
	    switch (vp->baseLong)
	      {
	      case A_: type = 0x0 ; break ;
	      case T_: type = 0xc ;break ;
	      case G_: type = 0x4 ; break ;
	      case C_: type = 0x8 ; break ;
	      }
	    type = 0xc & (type ^ flip) ; /* flip the last 4 bits : A<->T   G<->C */
	    type |= 0x20 ;
	    break ;
	  case INSERTION_DOUBLE:
	    type = 0x32 ;
	    break ;
	  case INSERTION_TRIPLE:
	    type = 0x33 ;
	    break ;
	  case TROU_DOUBLE:
	    type = 0x38 ;
	    break ;
	  case TROU_TRIPLE:
	    type = 0x3c ;
	    break ;
	  default:
	    break ;
	  }
	if (type)
	  (array (aa, type, int)) += 1 ;
      }
  return ;
} /* mergeErrors */

/*************************************************************************************/
/*************************************************************************************/

static BOOL chenillette (Array  dnaArray, int x, int width, int *dxLp, int *dxRp, int xMax)
{
  const unsigned char *ccp ;
  unsigned char chenille[width], *cp ;
  int i, jL, jR ;
  const unsigned char *dna = arrp (dnaArray, 0, unsigned char) ;

  if (xMax == 0) xMax = arrayMax (dnaArray) ;
  memcpy (chenille, dna + x, width) ; 
  /* move left */
  for (ccp = dna + x, i = 0, jL = -1, cp = chenille ; *cp == *ccp && i + x >= 0 ; 
       ccp--, i--, cp = chenille + (((x+1)*width+i) % width))
    jL++ ;
  /* move right */
  for (ccp = dna + x + width, i = jR = 0, cp = chenille ; *cp == *ccp  && x + i + width < xMax; 
       ccp++, i++, cp = chenille + (i % width))
    jR++ ;

  *dxLp = jL ; *dxRp = jR ;
  return jL + jR > 0 ? TRUE : FALSE ;
} /* chenillette */

/*************************************************************************************/

BOOL pushErrorsLeftRight (Array errors, Array dna, Array dnaG, BOOL left)
{
  BOOL pushed = FALSE ;
  int nerr = errors ? arrayMax (errors) : 0 ;
  if (nerr)
    {
      A_ERR *up = arrp (errors, 0, A_ERR) ;
      for (int i = 0 ; i < nerr ; i++, up++)
	{
	  Array d = 0 ;
	  int x = 0, width = 0, xMax = 0 ;
	  switch (up->type)
	    {
	    case INSERTION:        d = dna ; width = 1 ; x = up->iShort + 0 ;  xMax = i < nerr - 1 ? up[1].iShort : 0 ; break ;
	    case INSERTION_DOUBLE: d = dna ; width = 2 ; x = up->iShort + 0 ;  xMax = i < nerr - 1 ? up[1].iShort : 0 ; break ;
	    case INSERTION_TRIPLE: d = dna ; width = 3 ; x = up->iShort + 0 ;  xMax = i < nerr - 1 ? up[1].iShort : 0 ; break ;
	    case TROU:             d = dnaG ; width = 1 ; x = up->iLong ;  xMax = i < nerr - 1 ? up[1].iLong : 0 ; break ;
	    case TROU_DOUBLE:      d = dnaG ; width = 2 ; x = up->iLong ;  xMax = i < nerr - 1 ? up[1].iLong : 0 ; break ;
	    case TROU_TRIPLE:      d = dnaG ; width = 3 ; x = up->iLong ;  xMax = i < nerr - 1 ? up[1].iLong : 0 ; break ;
	    default : break ;
	    }
	  if (width)
	    {
	      int dxL = 0, dxR = 0 ;
	      if (chenillette (d, x, width, &dxL, &dxR, xMax))
		{
		  pushed = TRUE ;
		  up->iShort += (left ? -dxL : dxR) ;
		  up->iLong += (left ? -dxL : dxR) ;
		}
	    }
	}
    }
  return pushed ;
} /* pushErrorsLeftRight */


/*************************************************************************************/
/**************************************************************/

static BOOL alignExtendHit (Array dna, Array dnaG, Array dnaGR, Array err
			    , BOOL isDown, int chromLength
			    , int *a1p, int *a2p, int *x1p, int *x2p
			    , int errCost
			    , int DA
			    , int errMax, int minAli, int maxJump
			    )
{
  int nN = 0, dx = 0, nerr = 0 ;
  int x1 = *x1p, x2 = *x2p ;
  int a1 = *a1p, a2 = *a2p ;
  int pass = 0 ;
  arrayMax (err) = 0 ;

  errMax = (0 && DA) ? 0 : errMax ; /* avec 1: on perd les centres des exons */
  
  if (DA == 0x1) errMax = -2 ; /* extend left */
  if (DA == 0x2) errMax = -3 ; /* extend right */

  if (! isDown)
    {
      Array dummy = dnaG ; dnaG = dnaGR ; dnaGR = dummy ;
      a1 = chromLength - a1 + 1 ; a2 = chromLength - a2 + 1 ;
      *a1p = a1 ; *a2p = a2 ;
    }

 retry :
  arrayMax (err) = 0 ;
  aceDnaDoubleTrackErrors (dna, &x1, &x2, TRUE /* bio coordinates, extend = TRUE */
			   , dnaG, dnaGR, &a1, &a2
			   , &nN, err, maxJump
			   , errMax     /* errMax |   -3:extend right ,   -2:extend left */
			   , TRUE, 0) ;
  if (x1 > *x1p || x2 < *x2p)
    return FALSE ;
  dx = x2 - x1 + 1 ;
  if (*a1p < *a2p && (a1 > a2 || a1 > *a1p || a2 < *a2p))
    return FALSE ;
  if (*a1p > *a2p && (a1 < a2 || a1 < *a1p || a2 > *a2p))
    return FALSE ;
  nerr = arrayMax (err) ;
  /* chenillette */
  if (nerr)
    pushErrorsRight (err, dna, dnaG) ;
  /* sanitize */
  if (nerr > 1 && x1 < *x1p && !pass)
    {
      A_ERR *up = arrp (err, 0, A_ERR) ;
      A_ERR *vp = up + 1 ;
      for (int i = 0 ; i < nerr - 1 ; i++, up++, vp++)
	if (up->iShort > vp->iShort)
	  {
	    pass = 1 ;  /* retry only once */
	    errMax = -3 ;
	    goto retry ;
	  }
    }
  /* reclip */
  /* clip left errors */
  if (nerr)
    {
      int i, j, y1 = x1 - 1, y2 = x2 - 1 ;  /* natural coordinates */
      A_ERR *up = arrp (err, 0, A_ERR) ;
      A_ERR *vp = up ;
      BOOL wonder = TRUE ;
      
      for (i = j = 0 ; i < nerr ; i++, up++)
	{
	  if (wonder && errCost > (up->iShort - y1)) /* clip this error */
	    {
	      x1 = up->iShort + 1 ; /* +1 for bio coordinates */
	      a1 = up->iLong + 1 ;  /* +1 for bio coordinates */
	      switch (up->type)
		{
		case AMBIGUE: break ;
		case INSERTION_TRIPLE: x1 += 3 ; break ;
		case TROU_TRIPLE: a1 += 3 ;break ;
		case INSERTION_DOUBLE: x1 += 2 ; break ;
		case TROU_DOUBLE: a1 += 2 ; break ;
		case INSERTION: x1++ ; break ;
		case  TROU: a1++ ; break ;
		default : a1++ ; x1++ ; break ;
		}
	      y1 = x1 - 1 ; /* natural coordinates */
	      continue ;
	    }
	  else  /* register all remaining errors */
	    {	      
	      wonder = FALSE ;
	      if (j < i) *vp = *up ;
	      j++ ; vp++ ;
	    }
	}
      nerr =  arrayMax (err) = j ; /* some 5' errors are dropped */
	    
      wonder = TRUE ;
      if (nerr)
	for (i = nerr - 1, up = arrp (err, i, A_ERR) ; i >= 0 ; i--, up--)
	  {
	    if (wonder && (nerr - i) * errCost > y2 - up->iShort) /* clip this error */
	      {
		nerr-- ;
		x2 = up->iShort - 1 + 1 ; /* +1 for bio coordinates */
		a2 = up->iLong  - 1 + 1 ; /* +1 for bio coordinates */
		y2 = x2 - 1 ; /* natural coordinates */
		continue ;
	      }
	  }
      arrayMax(err) = nerr ; /* some 3' errors are dropped */
    }
  
  if (x1 > *x1p || x2 < *x2p)
    return FALSE ;
  if (*a1p < *a2p && (a1 > a2 || a1 > *a1p || a2 < *a2p))
    return FALSE ;
  if (*a1p > *a2p && (a1 < a2 || a1 < *a1p || a2 > *a2p))
    return FALSE ;

  if (! isDown)
    {
      a1 = chromLength - a1 + 1 ; a2 = chromLength - a2 + 1 ;
    }
  
  *x1p = x1 ; *x2p = x2 ;
  *a1p = a1 ; *a2p = a2 ;
  dx = x2 - x1 + 1 ;
  int dnaLn = arrayMax (dna) ;
  minAli = DA ? 8 : (dnaLn < minAli ? dnaLn : minAli) ;
  if (dx < minAli)
    return FALSE ;
  if (errMax >= 0 &&  nerr > errMax)
    return FALSE ;
  if (dx < nerr * errCost)
    return FALSE ;

  return TRUE ;
} /* alignExtendHit */

/**************************************************************/
/**************************************************************/

/* Is the unaligned end of a read, n bases starting at cp, a polyA (step = 1, base = A_), or a polyT on its left side (step = -1, base = T_)
 *   At least 7 A and 90% A in the first 30 bases, then at most 9 other bases
 *   or 90% A in the first 40 bases, then the tail may have any length, and may be followed by an adaptor
 */
static BOOL alignIsPolyA (const char *cp, int n, int step, char base)
{
  int nA = 0 ;
  int n1 = (n >= 40 ? 40 : (n > 30 ? 30 : n)) ;
  
  for (int i = 0 ; i < n1 ; i++, cp += step)
    if (*cp == base)
      nA++ ;
  return nA >= 7 && 10 * nA >= 9 * n1 ? TRUE : FALSE ;
} /* alignIsPolyA */

/**************************************************************/

/* Recognize the trans-spliced leader in the dx unaligned bases, at the left end of the alignment, which starts at base x
 *    or, isRight, at the right end, which finishes at base x, then the read is antisense and we search the complement of the SL
 *   The end of the SL may match the genome, it always finishes by AG as the acceptor of the intron, so try to clip up to 5 aligned bases
 *   At least 7 bases and 90% identity. The 12 SLs are very similar, so the first acceptable SL is often wrong: select the best one
 *      if the visible part of the SL is too short to distinguish them, the smallest number prevails
 * return the SL number, i.e. 1 for SL1, or 0 if not found. SL0 is reserved for the accumulation of 5' ends without a recognized SL
 * *dip: number of aligned bases to clip
 */
static int alignFindSL (const PP *pp, Array dna, int x, int dx, BOOL isRight, int *dip)
{
  int bestSl = 0, bestScore = 0 ;
  int ln = arrayMax (dna) ;
  
  for (int iSl = 0 ; iSl < arrayMax (pp->SLs) ; iSl++)
    {
      const char *sl = array (pp->SLs, iSl, char *) ;
      int slMax = strlen (sl) ;
      for (int di = 0 ; di < 6 ; di++)
	{
	  int i, n = 0, score ;
	  int k = isRight ? x - di : x - 2 + di ;  /* first base to compare, zero based */
	  if (k < 0 || k >= ln)
	    continue ;
	  const char *cp = arrp (dna, k, char) ;
	  for (i = 0 ; i < dx + di && i < slMax ; i++)
	    {  /* start from the last base of the SL */
	      char cc = isRight ? complementBase (cp[i]) : cp[-i] ;
	      n += (cc == sl[slMax - i - 1] ? 1 : 0) ;
	    }
	  score = n - 4 * (i - n) ;
	  if (n > 6 && 10 * n >= 9 * i && score > bestScore)
	    { bestScore = score ; bestSl = iSl + 1 ; *dip = di ; }
	}
    }
  return bestSl ;
} /* alignFindSL */

/**************************************************************/

static int alignFormatLeftOverhang (const PP *pp, BB *bb, ALIGN *up, Array dna, Array dnaG, Array dnaGR, ADAPTORS *adaptors, int ii0, int mult)
{
  int x1 = up->x1 ;
  int slBonus = 4 ;
  int leftClip = up->leftClip ;  /* already initialized to 0 */
  BOOL doUpper = FALSE ;
  BOOL isFirst = FALSE ;
  char buf[32] = {0} ;
      
  int dx = x1 - 1 ;
  int Dx = dx ;
  if (dx > 30) { dx = 30 ; }

  if (ii0 == 0 || up[-1].read != up[0].read)
    isFirst = TRUE ;
  else
    {
      if (dx > x1 - up[-1].x2 - 1)
	dx = x1 - up[-1].x2 - 1 ;
    }

  char *cp = arrp (dna, x1 - 2, char) ; /* last unaligned base */
  for (int i = 0 ; i < dx ; i++, cp--)
    {
      buf[i] = complementBase(*cp) ;
    }
  
  if (isFirst && dx > 4)
    {
      long int *overH = (up->read & 0x1 ? bb->runStat.overhangL2 : bb->runStat.overhangL1) ;
      if (up->targetClass == 'G')
	{
	  int first = -1 ;
	  cp = arrp (dna, x1 - 2, char) ; /* last unaligned base */
	  int cc = complementBase(*cp) ;
	  switch (cc)
	    {
	    case A_:
	      first = 0 ;
	      break ;
	    case T_:
	      first = 1 ;
	      break ;
	    case G_:
	      first = 2 ;
	      break ;
	    case C_:
	      first = 3 ;
	      break ;
	    default:
	      goto done ;
	    }

	  /* search for a polyT */
	  
	  /* may be we should look for the adaptor before Dx - dx */
	  if (bb->isRna >= 0 && alignIsPolyA (arrp (dna, x1 - 2, char), Dx, -1, T_))
	    {
	      POLYA *zp = arrayp (bb->confirmedPolyAs, arrayMax (bb->confirmedPolyAs), POLYA) ;
	      zp->chrom = up->chrom ^ 0x1 ;
	      zp->a1 = up->a1 ;           /* polyA_after_base: last base of the RNA before the polyA, here the first aligned base */
	      if (up->chrom & 0x1)        /* at this stage a1, a2 are not yet converted to the plus strand */
		zp->a1 = arrayMax (dnaG) - zp->a1 + 1 ;
	      zp->run = bb->run ;
	      zp->n = mult ;
	      doUpper = TRUE ;
	      bb->runStat.nClippedPolyT += mult ;
	      leftClip = x1 - 1 ;
	      if (up->read & 0x1) 
		bb->runStat.p.nClippedBase2 -= leftClip * mult ; /* number of bases after clipping */
	      else
		bb->runStat.p.nClippedBase1 -= leftClip * mult ; /* number of bases after clipping */

	      goto done ; /* do not polute the search for the adaptor with the presence of a polyT */
	    }
	  
	  cp = arrp (dna, x1 - 2, char) ; /* last unaligned base */
	  for (int i = 0 ; i < dx ; i++, cp--)
	    {
	      cc = complementBase(*cp) ;
	      int ii = 150 * first + 5 * i ;
	      switch (cc)
		{
		case A_:
		  overH[ii + 0] += mult ;
		  break ;
		case T_:
		  overH[ii + 1] += mult ;
		  break ;
		case G_:
		  overH[ii + 2] += mult ;
		  break ;
		case C_:
		  overH[ii + 3] += mult ;
		  break ;
		default:
		  overH[ii + 4] += mult ;
		  break ;
		}
	    }

	  /* try to recognize the SLs */
	  int di = 0 ;
	  int nSL = (bb->isRna >= 0 && bb->isWorm && pp->SLs) ? alignFindSL (pp, dna, x1, Dx, FALSE, &di) : 0 ;
	  if (nSL)
	    {
	      doUpper = TRUE ;
	      bb->runStat.nClippedSls[nSL] += mult ;
	      leftClip = x1 - 1 + di ;
	      if (up->read & 0x1) 
		bb->runStat.p.nClippedBase2 -= leftClip * mult ; /* number of bases after clipping */
	      else
		bb->runStat.p.nClippedBase1 -= leftClip * mult ; /* number of bases after clipping */
	      up->x1 += di ;
	      up->a1 += di ;
	      up->ali -= di ;
	      for (ALIGN *vp = up ; vp->read == up->read && vp->chain == up->chain ; vp++)
		{
		  vp->score += slBonus - di ;
		  vp->chainScore += slBonus - di ;
		  vp->chainAli -= di ;
		  vp->chainX1 += di ;
		  vp->chainA1 += di ;
		}
	      SLS *zp = arrayp (bb->confirmedSLs, arrayMax (bb->confirmedSLs), SLS) ;
	      zp->chrom = up->chrom ;
	      zp->a1 = up->a1 ;           /* first base of the RNA after the SL */
	      if (up->chrom & 0x1)        /* at this stage a1, a2 are not yet converted to the plus strand */
		zp->a1 = arrayMax (dnaG) - zp->a1 + 1 ;
	      zp->run = (bb->run << 4) | (nSL & 0xf) ;
	      zp->n = mult ;
	      goto done ;
	    }
	  
	  /* try to recognize the known adaptor */
	  const unsigned char *adaptor = (up->read & 0x1 ? adaptors->a2L : adaptors->a1L) ;
	  if (adaptor[0])
	    {
	      int jj, iAmax = 1 ; /* arrayMax (aa) ; */
	      for (int iA = 0 ; iA < iAmax ; iA++)
		{	      
		  int iMax = ustrlen (adaptor) ;
		  for (int di = 0 ; di < 6 ; di++)
		    {
		      int i, n = 0 ;
		      if (iMax > 30) iMax = 30 ;
		      if (x1 - di < 0 || x1 - di >= arrayMax (dna)) continue ;		      
		      cp = arrp (dna, x1 - 2 + di, char) ; /* x1 - 2 =  first unaligned base */
		      for (i = 0 ; i < dx + di && i < 30 && i < iMax ; i++)
			n +=  (cp[-i] == complementBase(adaptor[i]) ? 1 : 0) ;
		      if (n > 6 && 10 * n >= 9 * i)
			{
			  ALIGN *vp ;
			  
			  doUpper = TRUE ;
			  if (up->read & 0x1) 
			    {
			      bb->runStat.p.nClippedAdaptor2L += mult ;
			      bb->runStat.p.nClippedBase2 -= n * mult ; /* number of bases after clipping */
			    }
			  else
			    {
			      bb->runStat.p.nClippedAdaptor1L += mult ;
			      bb->runStat.p.nClippedBase1 -= n * mult ; /* number of bases after clipping */
			    }
			  leftClip = x1 - 1 + di ;
			  up->x1 += di ;
			  up->ali -= di ;
			  up->a1 += (up->a1 < up->a2 ? di :- di) ;
			  cp = arrp (dna, up->x1 - 1, char) ;
			  if (1 && di > 0) /* extend the unaligned buffer */
			    {
			      for (int i = 30 ; i >= di ; i--)
				buf[i] = buf[i- di] ;
			      for (int i = 0 ; i < di ; i++)
				buf[i] = complementBase(cp[-i - 1]) ; 
			      buf[31] = 0 ;
			    }
			    
			  for (vp = up, jj = ii0 ; jj < iMax && vp->read == up->read && vp->chain == up->chain ; jj++, vp++)
			    {
			      vp->score -= di ;
			      vp->chainScore -= di ;
			      vp->chainAli -= di ;
			      vp->chainX1 += di ;
			      vp->chainA1 += di ;
			    }
			  goto done ;
			}
		    }	
		}
	    }
	}
    }
 done:
  for (int i = 0 ; i < dx ; i++)
    buf[i] = dnaDecodeChar[(int)buf[i]] ;
  if (doUpper)
    bufferToUpper (buf) ;
  if (strlen (buf) > 0)
    dictAdd (bb->dict, buf, &up->leftOverhang) ;

  up->leftClip = leftClip ;
  return leftClip ;
} /* alignFormtLeftOverhang */

/**************************************************************/

static int alignFormatRightOverhang (const PP *pp, BB *bb, ALIGN *up, Array dna, Array dnaG, Array dnaGR, ADAPTORS *adaptors, int ii0, int iiMax, int mult)
{
  int x2 = up->x2 ;
  int ln = arrayMax (dna) ; /* length to align */
  int rightClip = ln ;
  BOOL doUpper = FALSE ;
  int slBonus = 4 ;
  
  if (x2 < ln)
    {
      int cc ;
      int dx = ln - x2 ;
      int Dx = dx ;
      char buf[32] ;
      memset (buf, 0, 32) ;
      if (dx > 30) { dx = 30 ; }
      char *cp = arrp (dna, x2, char) ; /* first unaligned base */
      long int *overH = (up->read & 0x1 ? bb->runStat.overhangR2 : bb->runStat.overhangR1) ;
      
      for (int i = 0 ; i < dx ; i++, cp++)
	{
	  buf[i] = *cp ;
	}
      
      if (ii0 == iiMax - 1 || up[1].read != up[0].read)
	/* isLast, proceed and look for polyA and adaptors */ ;
      else
	{ /* even if we change chain, we do not want i think to search a polyA or adaptor */
	  int dx1 = up[1].x1 - up[0].x2 - 1 ;
	  if (dx1 >= 0 && dx1 < 32 && dx > dx1)
	    {
	      dx = dx1 ;
	      buf[dx] = 0 ;
	    }	  
	  goto done ;  
	}

      cp = arrp (dna, x2, char) ; /* first unaligned base */
      if (1)
	{
	  int first = -1 ;
	  int cc = *cp ;
	  switch (cc)
	    {
	    case A_:
	      first = 0 ;
	      break ;
	    case T_:
	      first = 1 ;
	      break ;
	    case G_:
	      first = 2 ;
	      break ;
	    case C_:
	      first = 3 ;
	      break ;
	    default:
	      goto done ;
	    }


	  /* search for a polyA */
	  if (up->targetClass == 'G')
	    {
	      /* may be we should look for the adaptor before Dx - dx */
	      if (bb->isRna >= 0 && alignIsPolyA (arrp (dna, x2, char), Dx, 1, A_))
		{
		  POLYA *zp = arrayp (bb->confirmedPolyAs, arrayMax (bb->confirmedPolyAs), POLYA) ;
		  zp->chrom = up->chrom ;
		  zp->a1 = up->a2 ;       /* polyA_after_base: last aligned base, i.e. 106 if the polyA starts at 107 */
		  if (up->chrom & 0x1)    /* at this stage a1, a2 are not yet converted to the plus strand */
		    zp->a1 = arrayMax (dnaG) - zp->a1 + 1 ;
		  zp->run = bb->run ;
		  zp->n = mult ;
		  doUpper = TRUE ;
		  if (up->read & 0x1) 
		    bb->runStat.p.nClippedBase2 -= Dx * mult ; /* number of bases after clipping */
		  else
		    bb->runStat.p.nClippedBase1 -= Dx * mult ; /* number of bases after clipping */
		  bb->runStat.nClippedPolyA += mult ;
		  rightClip = x2 ;
		  goto done ; /* do not polute the search for the adaptor with the presence of a polyA */
		}
	    }
	  
	  /* try to recognize the SLs, the read is antisense, before the histogram, otherwise the SL could be mistaken for an adaptor */
	  int di = 0 ;
	  int nSL = (bb->isRna >= 0 && bb->isWorm && pp->SLs) ? alignFindSL (pp, dna, x2, Dx, TRUE, &di) : 0 ;
	  if (nSL)
	    {
	      doUpper = TRUE ;
	      bb->runStat.nClippedSls[nSL] += mult ;
	      rightClip = x2 - di ;
	      if (up->read & 0x1) 
		bb->runStat.p.nClippedBase2 -= (ln - rightClip) * mult ; /* number of bases after clipping */
	      else
		bb->runStat.p.nClippedBase1 -= (ln - rightClip) * mult ; /* number of bases after clipping */
	      up->x2 -= di ;
	      up->a2 -= di ;
	      up->ali -= di ;
	      int jj = ii0 ;
	      for (ALIGN *vp = up ; jj >= 0 && vp->read == up->read && vp->chain == up->chain ; jj--, vp--)
		{
		  vp->score += slBonus - di ;
		  vp->chainScore += slBonus - di ;
		  vp->chainAli -= di ;
		  vp->chainX2 -= di ;
		  vp->chainA2 -= di ;
		}
	      SLS *zp = arrayp (bb->confirmedSLs, arrayMax (bb->confirmedSLs), SLS) ;
	      zp->chrom = up->chrom ^ 0x1 ; /* strand of the RNA */
	      zp->a1 = up->a2 ;           /* first base of the RNA after the SL */
	      if (up->chrom & 0x1)        /* at this stage a1, a2 are not yet converted to the plus strand */
		zp->a1 = arrayMax (dnaG) - zp->a1 + 1 ;
	      zp->run = (bb->run << 4) | (nSL & 0xf) ;
	      zp->n = mult ;
	      goto done ;
	    }
	  
	  /* A read starts with its insert, so the alignment must be longer than the unaligned bases before it
	   * Otherwise it may be a chance match: in a large genome, we often find a piece of the adaptor itself,
	   * it matches in all the reads and the histogram of the overhangs would show a wrong adaptor
	   */
	  BOOL isInsert = up->chainX1 - 1 < up->chainAli ? TRUE : FALSE ;
	  cp = arrp (dna, x2, char) ; /* first unaligned base */
	  for (int i = 0 ; isInsert && i < dx ; i++, cp++)
	    {
	      cc = *cp ;
	      int ii = 150 * first + 5 * i ;
	      switch (cc)
		{
		case A_:
		  overH[ii + 0]+= mult ;
		  break ;
		case T_:
		  overH[ii + 1]+= mult ;
		  break ;
		case G_:
		  overH[ii + 2]+= mult ;
		  break ;
		case C_:
		  overH[ii + 3]+= mult ;
		  break ;
		default:
		  overH[ii + 4]+= mult ;
		  break ;
		}
	    }
	}
	      
      /* try to recognize the known adaptor */
      const unsigned char *adaptor = (up->read & 0x1 ? adaptors->a2R : adaptors->a1R) ;
      if (adaptor[0])
	{
	  int iAmax = 1 ;
	  for (int iA = 0 ; iA < iAmax ; iA++)
	    {	      
	      int iMax = ustrlen (adaptor) ;
	      for (int di = 0 ; di < 6 ; di++)
		{
		  int jj, i, n = 0 ;
		  if (iMax > 30) iMax = 30 ;
		  if (x2 - di < 0 || x2 - di >= arrayMax (dna)) continue ;
		  cp = arrp (dna, x2 - di, char) ; /* x2 =  first unaligned base */
		  for (i = 0 ; i < dx + di && i < iMax ; i++)
		    n +=  (cp[i] == adaptor[i] ? 1 : 0) ;
		  if ((n >= 12 ) || (n > 6 && 10 * n >= 9 * i))
		    {
		      ALIGN *vp ;
		      doUpper = TRUE ;
		      if (up->read & 0x1) 
			{
			  bb->runStat.p.nClippedAdaptor2R += mult ;
			  bb->runStat.p.nClippedBase2 -= n * mult ; /* number of bases after clipping */
			}
		      else
			{
			  bb->runStat.p.nClippedAdaptor1R += mult ;
			  bb->runStat.p.nClippedBase1 -= n * mult ;
			}
		      rightClip = x2 - di ;

		      up->x2 -= di ;
		      up->ali -= di ;
		      up->a2 -= (up->a1 < up->a2 ? di :- di) ;
		      cp = arrp (dna, up->x2, char) ;
		      if (1 && di > 0) /* extend the unaligned buffer */
			{
			  for (int i = 30 ; i >= di ; i--)
			    buf[i] = buf[i- di] ;
			  for (int i = 0 ; i < di ; i++)
			    buf[i] = cp[i] ;
			  buf[31] = 0 ;
			}
		      for (vp = up, jj = ii0 ; jj >= 0 && vp->read == up->read && vp->chain == up->chain ; jj--, vp--)
			{
			  vp->score -= di ;
			  vp->chainScore -= di ;
			  vp->chainAli -= di ;
			  vp->chainX2 -= di ;
			  vp->chainA2 -= di ;
			}
		      goto done ;
		    }
		}	
	    }
	}
    
    done:
      for (int i = 0 ; i < dx ; i++)
	buf[i] = dnaDecodeChar[(int)buf[i]] ;
      if (doUpper)
	bufferToUpper (buf) ;
      if (strlen (buf) > 0)
	dictAdd (bb->dict, buf, &up->rightOverhang) ;
    }
  
  up->rightClip = rightClip ;
  return rightClip ;
} /* alignFormatRightOverhang */

/**************************************************************/

static void alignFormatErrors (const PP *pp, BB *bb, ALIGN *up, Array dna, Array dnaG, Array dnaGR, int read, int  mult)
{
 A_ERR *ep = arrp (up->errors, 0, A_ERR) ;
  int ii, nerr = arrayMax (up->errors) ;
  vTXT txt1 = bb->txt1 ;
  vTXT txt2 = bb->txt2 ;
  char *sep ;
  int xShort, xLong  ;
  BOOL isUp = (up->chrom & 0x1) ;
  const BOOL debug = FALSE ;
  Array myDnaG = isUp ? dnaGR : dnaG ;
  
  if (debug)
    aceDnaShowErr (up->errors) ;
  vtxtClear (txt1) ;
  vtxtClear (txt2) ;

  for (ii = 0, sep = "" ; ii < nerr ; ii++, ep++, sep = ",")
   {
      xShort = ep->iShort + 1 ;
      xLong = ep->iLong + 1 ;
      int xLongR = arrayMax (dnaG) - xLong + 1 ; 

      if (xShort <= 0 || xLong <= 0 || xShort >= arrayMax (dna))
	continue ;
      switch (ep->type)
	{
	  case TYPE80:
	    {
	      char cc1a, cc2a ;
	      
	      cc1a = arr (myDnaG, (isUp ? xLong - 0 : xLong - 2), unsigned char) ;
	      cc2a = arr (myDnaG, (isUp ? xLong - 1 : xLong - 1), unsigned char) ;
	      
	      vtxtPrintf (txt1,"%s%d:%c%c>oo"
			  , sep
			  , xShort - 1
			  , isUp ? dnaDecodeChar[(int)cc2a] : dnaDecodeChar[(int)cc1a]
			  , isUp ? dnaDecodeChar[(int)cc1a] : dnaDecodeChar[(int)cc2a]
			  ) ;
	      vtxtPrintf (txt2,"%s%d:%c%c>oo"
			  , sep
			  , isUp ? xLongR - 1 : xLong - 1
			  , isUp ? dnaDecodeChar[(int)complementBase(cc1a)] : dnaDecodeChar[(int)cc1a]
			  , isUp ? dnaDecodeChar[(int)complementBase(cc2a)] : dnaDecodeChar[(int)cc2a]
			  ) ;
	      
	    }
	    break ;
	    
	case AMBIGUE:
	case ERREUR:
	  {
	    char ccS, ccL, ccSR, ccLR ;
	    
	    ccS = ep->baseShort ;
	    ccL = ep->baseLong ;
	    
	    ccSR = isUp ? complementBase(ccS) : ccS ; 
	    ccLR = isUp ? complementBase(ccL) : ccL ; 

	    ccS = dnaDecodeChar[(int)ccS] ;
	    ccL = dnaDecodeChar[(int)ccL] ;
	    ccSR = dnaDecodeChar[(int)ccSR] ;
	    ccLR = dnaDecodeChar[(int)ccLR] ;
	    
	    vtxtPrintf(txt1, "%s%d:%c>%c"
		       , sep
		       , xShort 
		       , ccL, ccS
		       ) ;

	    vtxtPrintf(txt2, "%s%d:%c>%c"
		       , sep
		       , isUp ? xLongR : xLong
		       , ccLR, ccSR
		       ) ;
	  }  
	  break ;
	case TROU: 
	  {
	    char *ss = "-", cc1L, cc1S, cc1LR ;
	    int da = isUp ? 1 : 0 ;
	    unsigned char *cp = arrp(myDnaG, xLong - 1, unsigned char) ;
	    
	    cc1L = cp[0] ;
	    cc1LR = isUp ? complementBase(cc1L) : cc1L ;
	    cc1S = cp[0] ;
	    
	    if (isUp)
	      while (cp[-1] == cp[0]) { da++; cp-- ;}
	    if (da>1) ss = "*-" ;
	    if (!isUp) { if (cp[-1] == cp[0]) ss = "*-" ; }
	    
	    cc1S = dnaDecodeChar[(int)cc1S] ;
	    cc1LR = dnaDecodeChar[(int)cc1LR] ;

	    vtxtPrintf (txt1, "%s%d:%s%c"
			, sep
			, xShort 
			, ss
			, cc1S
			) ;
	    vtxtPrintf (txt2, "%s%d:%s%c"
			, sep
			, isUp ? xLongR + da - 1 : xLong
			, ss 
			, cc1LR
			) ;
	  }
	  break ;

	case TROU_DOUBLE:
	  {
	    char *ss = "--", cc1L, cc2L, cc1S, cc2S, cc1LR, cc2LR ;
	    int da = isUp ? 1 : 0 ;
	    unsigned char *cp = arrp(myDnaG, xLong - 1, unsigned char) ;
	    
	    cc1S = cp[0] ;
	    cc2S = cp[1] ;
	    
	    if (isUp)
	      while (cp[-1] == cp[1]) { da++; cp-- ;}
	    if (da>1) ss = "*--" ;
	    if (!isUp) { if (cp[-1] == cp[1]) ss = "*--" ; }
	    
	    cc1L = cp[0] ;
	    cc2L = cp[1] ;
	    
	    cc1LR = isUp ? complementBase(cc2L) : cc1L ; 
	    cc2LR = isUp ? complementBase(cc1L) : cc2L ;
	    
	    cc1LR = dnaDecodeChar[(int)cc1LR] ;
	    cc2LR = dnaDecodeChar[(int)cc2LR] ;

	    cc1S = dnaDecodeChar[(int)cc1S] ;
	    cc2S = dnaDecodeChar[(int)cc2S] ;

	    vtxtPrintf (txt1, "%s%d:%s%c%c"
			, sep
			, xShort
			, ss
			, cc1S, cc2S
			) ;
	    vtxtPrintf (txt2, "%s%d:%s%c%c"
			, sep
			, isUp ? xLongR + da - 2 : xLong
			, ss 
			, cc1LR, cc2LR
			) ;
	  }
	  break ;
	case TROU_TRIPLE:
	  {
	    char *ss = "---", cc1L, cc2L, cc3L, cc1S, cc2S, cc3S, cc1LR, cc2LR, cc3LR  ;
	    int da = isUp ? 1 : 0 ;
	    unsigned char *cp = arrp(myDnaG, xLong - 1, unsigned char) ;
	    
	    cc1S = cp[0] ;
	    cc2S = cp[1] ;
	    cc3S = cp[2] ;
	    
	    if (isUp)
	      while (cp[-1] == cp[2]) { da++; cp-- ;}
	    if (da>1) ss = "*---" ;
	    if (!isUp) { if (cp[-1] == cp[2]) ss = "*---" ; }
	    
	    cc1L = cp[0] ;
	    cc2L = cp[1] ;
	    cc3L = cp[2] ;
	    
	    cc1LR = isUp ? complementBase(cc3L) : cc1L ; 
	    cc2LR = isUp ? complementBase(cc2L) : cc2L ;
	    cc3LR = isUp ? complementBase(cc1L) : cc3L ; 
	    
	    cc1LR = dnaDecodeChar[(int)cc1LR] ;
	    cc2LR = dnaDecodeChar[(int)cc2LR] ;
	    cc3LR = dnaDecodeChar[(int)cc3LR] ;

	    cc1S = dnaDecodeChar[(int)cc1S] ;
	    cc2S = dnaDecodeChar[(int)cc2S] ;
	    cc3S = dnaDecodeChar[(int)cc3S] ;

	    vtxtPrintf (txt1, "%s%d:%s%c%c%c"
			, sep
			, xShort 
			, ss
			, cc1S, cc2S, cc3S
			) ;
	    vtxtPrintf (txt2, "%s%d:%s%c%c%c"
			, sep
			, isUp ? xLongR  + da - 3 : xLong
			, ss 
			, cc1LR, cc2LR, cc3LR
			) ;
	  }
	  break ;
	case INSERTION: 
	  {
	    char *ss = "+", cc1S, cc1LR ;
	    unsigned char *cp = arrp(dna, xShort - 1, unsigned char) ;

	    cc1S = cp[0] ;
	    cc1LR = isUp ? complementBase(cc1S) : cc1S ;

	    cc1S = dnaDecodeChar[(int)cc1S] ;
	    cc1LR = dnaDecodeChar[(int)cc1LR] ;
	    
	    int da = 0 ; 
	    if (isUp)
	      while (cp[-1] == cp[0]) { da++; cp-- ;}
	    if (da) ss = "*+" ;
	    if (!isUp) { if (cp[-1] == cp[0]) ss = "*+" ; }

	    vtxtPrintf (txt1, "%s%d:%s%c"
			, sep
			, xShort
			, ss
			, cc1S
			) ;
	    vtxtPrintf (txt2, "%s%d:%s%c"
			, sep
			, isUp ? xLongR + da + 1 : xLong
			, ss 
			, cc1LR
			) ;
	    
	  }
	  break ;

	case INSERTION_DOUBLE:
	  {
	    char *ss = "++", cc1S, cc2S, cc1L, cc2L, cc1LR, cc2LR ;
	    unsigned char *cp = arrp(dna, xShort - 1, unsigned char) ;

	    cc1S = cp[0] ;
	    cc2S = cp[1] ;

	    int da = 0 ; 
	    if (isUp)
	      while (cp[-1] == cp[1]) { da++; cp--;}
	    if (da) ss = "*++" ;
	    if (!isUp) { if (cp[-1] == cp[1]) ss = "*++" ; }

	    cc1L = cp[0] ;
	    cc2L = cp[1] ;
	    cc1LR = isUp ? complementBase(cc2L) : cc1L ;
	    cc2LR = isUp ? complementBase(cc1L) : cc2L ;

	    cc1S = dnaDecodeChar[(int)cc1S] ;
	    cc2S = dnaDecodeChar[(int)cc2S] ;
	    cc1LR = dnaDecodeChar[(int)cc1LR] ;
	    cc2LR = dnaDecodeChar[(int)cc2LR] ;

	    vtxtPrintf (txt1, "%s%d:%s%c%c"
			, sep
			, xShort
			, ss
			, cc1S
			, cc2S
			) ;
	    vtxtPrintf (txt2, "%s%d:%s%c%c"
			, sep
			, isUp ? xLongR  + da + 1 : xLong
			, ss 
			, cc1LR
			, cc2LR
			) ;
	  }
	  break ;
	  
	case INSERTION_TRIPLE:
	  {
	    char *ss = "+++", cc1S, cc2S, cc3S, cc1L, cc2L, cc3L, cc1LR, cc2LR, cc3LR ;
	    unsigned char *cp = arrp(dna, xShort - 1, unsigned char) ;

	    cc1S = cp[0] ;
	    cc2S = cp[1] ;
	    cc3S = cp[2] ;

	    int da = 0 ;
	    if (isUp)
	      while (cp[-1] == cp[2]) { da++; cp-- ;}
	    if (da) ss = "*+++" ;
	    if (!isUp) { if (cp[-1] == cp[2]) ss = "*+++" ; }

	    cc1L = cp[0] ;
	    cc2L = cp[1] ;
	    cc3L = cp[2] ;

	    cc1LR = isUp ? complementBase(cc3L) : cc1L ;
	    cc2LR = isUp ? complementBase(cc2L) : cc2L ;
	    cc3LR = isUp ? complementBase(cc1L) : cc3L ;

	    cc1S = dnaDecodeChar[(int)cc1S] ;
	    cc2S = dnaDecodeChar[(int)cc2S] ;
	    cc3S = dnaDecodeChar[(int)cc3S] ;
	    cc1LR = dnaDecodeChar[(int)cc1LR] ;
	    cc2LR = dnaDecodeChar[(int)cc2LR] ;
	    cc3LR = dnaDecodeChar[(int)cc3LR] ;

	    vtxtPrintf (txt1, "%s%d:%s%c%c%c"
			, sep
			, xShort
			, ss
			, cc1S
			, cc2S
			, cc3S
			) ;
	    vtxtPrintf (txt2, "%s%d:%s%c%c%c"
			, sep
			, isUp ? xLongR + da + 1 : xLong
			, ss 
			, cc1LR
			, cc2LR
			, cc3LR
			) ;
	    
	  }
	  break ;
      
	default:
	  vtxtPrintf(txt2, "%s%d:%c>%c"
		     , sep
		     , isUp ? xLongR : xLong
		     , 'Z', 'Z'
		     ) ;
	  
	  vtxtPrintf(txt1, "%s%d:%c>%c"
		     , sep
		     , xShort 
		     , 'Z', 'Z'
		     ) ;
	}
    }

  #ifdef JUNK
  int nk1 = strlen (vtxtPtr (txt1)) ;
  int nk2 = strlen (vtxtPtr (txt2)) ;
  if (nk1 > 200)
    invokeDebugger () ;
  if (nk2 > 200)
    invokeDebugger () ;
  if (bb->lane == 169)
    {
      nnE++ ;
      fprintf (myErrFile, "nnE=%d\tread=%d::%s\n%s\n\n", nnE, read, vtxtPtr (txt1), vtxtPtr (txt2)) ;
      fflush (myErrFile) ;
    }
  #endif
  
  dictAdd (bb->errDict, vtxtPtr (txt1), &up->errShort) ;
  dictAdd (bb->errDict, vtxtPtr (txt2), &up->errLong) ;
  
  return ;
} /* alignFormatErrors */

/**************************************************************/

static void alignClipErrorLeft (ALIGN *vp, int errCost)
{
  A_ERR *ep ;
  int i, iMax = arrayMax (vp->errors) ;
  int bestMax = -1 ;
  int x1 = vp->x1 ;
  
  if (iMax)
    {
      for (i = 0, ep = arrp (vp->errors, i, A_ERR) ; i < iMax ; i++, ep++)
	{
	  int dx = ep->iShort - x1 ;
	  if (dx < (i+1) * errCost)
	    { bestMax = i ; x1 = ep->iShort ; }
	}
      if (bestMax > -1)
	{
	  ep = arrp (vp->errors, bestMax, A_ERR) ;
	  if (0 && ep->iShort > vp->x2 - 5)
	    return ;
	  vp->x1 = ep->iShort + 2 ; /* last exact base */
	  if (vp->a1 < vp->a2)
	    vp->a1 = ep->iLong + 2 ;
	  else
	    {
	      vp->a1 = ep->iLong - 0 ;
	    }
	  switch (ep->type)
	    {   
	    case INSERTION:
	      vp->x1++ ;
	      break ;
	    case INSERTION_DOUBLE:
	      vp->x1 += 2 ;
	      break ;
	    case INSERTION_TRIPLE:
	      vp->x1 += 3 ;
	      break ;
	    case TROU:
	      vp->a1 += ((vp->chrom & 0x1) ? -1: 1) ;
	      break ;
	    case TROU_DOUBLE:
	      vp->a1 += ((vp->chrom & 0x1) ? -2: 2) ;
	      break ;
	    case TROU_TRIPLE:
	      vp->a1 += ((vp->chrom & 0x1) ? -3 : 3) ;
	      break ;
	    default:
	      break ;
	    }
	  int k = bestMax + 1 ;
	  for (i = 0, ep = arrp (vp->errors, i, A_ERR) ; i < iMax - k ; i++, ep++)
	    *ep = *(ep + k) ;
	  arrayMax (vp->errors) -= k ;	    
	}
    }
  
  
  return ;
} /* alignClipErrorLeft */

/**************************************************************/

static void alignClipErrorRight (ALIGN *vp, int errCost)
{
  A_ERR *ep ;
  int i, iMax = arrayMax (vp->errors) ;
  int bestMax = iMax ;
  int x2 = vp->x2 ;
  
  if (iMax)
    {
      for (i = iMax - 1, ep = arrp (vp->errors, i, A_ERR) ; i >= 0 ; i--, ep--)
	{
	  int dx = x2 - ep->iShort ;
	  if (dx < (bestMax - i) * errCost)
	    { bestMax = i ; x2 = ep->iShort; }
	}
      if (bestMax < iMax)
	{
	  ep = arrp (vp->errors, bestMax, A_ERR) ;
	  vp->x2 = ep->iShort ; /* last exact base */
	  vp->a2 = ep->iLong ;
	  arrayMax (vp->errors) = bestMax ;
	}
    }

  return ;
} /* alignClipErrorRight */

/**************************************************************/

static int alignLocateChains (Array bestAp, Array aa, int myRead, BOOL cleanUp)
{
  int i1, i2, jj, iMax = arrayMax (aa) ;
  ALIGN *up, *vp ;
  
  bestAp = arrayReCreate (bestAp, keySetMax (bestAp), KEY) ;
  if (iMax)
    {
      for (i1 = i2 = jj = 0, up = vp = arrp (aa, 0, ALIGN) ; i1 < iMax ; i1++, up++)
	{
	  if (up->chain > 0 && up->a1 <= up->a2)
	    {
	      if (vp < up) *vp = *up ;
	      if (vp->read == myRead && vp->chain > jj)
		{
		  jj = vp->chain ;
		  array (bestAp, jj, int) = i2 + 1 ;
		}
	      vp++ ; i2++ ;
	    }
	}
      iMax = arrayMax (aa) = i2 ;
    }
  
  up = arrayp (aa, iMax, ALIGN) ;
  memset (up, 0, sizeof (ALIGN)) ; /* force a null record */
  arrayMax (aa) = iMax ;
  
  if (iMax)
    {
      int read = -1 ;
      int bestScore = 0 ;
      int bestAli = 0 ;
      for (i1 = 0, up = arrp (aa, 0, ALIGN) ; i1 < iMax ; i1++, up++)
	{
	  if (up->read != myRead) continue ;
	  int chain = up->chain ;
	  int chainX1 = up->x1 ;
	  int chainA1 = up->a1 ;
	  int chainAli = up->x2 - up->x1 + 1 ;
	  int x2 = up->x2 ;
	  int a2 = up->a2 ;
	  int chainScore = up->score ;
	  read = up->read ;
	  for (i2 = i1 + 1, vp = up + 1 ; i2 < iMax && vp->chain == chain && vp->read == read ; vp++, i2++)
	    {
	      if (vp->read != myRead) continue ;
	      int x1 = vp->x1 ;
	      chainScore += vp->score ;
	      if (x1 < x2 + 1) chainScore -= x2 + 1 - x1 ;
	      if (x1 < x2 +1) x1 = x2 + 1 ;
	      if (vp->x2 > x2) x2 = vp->x2 ;
	      if (x2 >= x1) chainAli += x2 - x1 + 1 ;
	      if (vp->a2 > a2) a2 = vp->a2 ;
	    }
	  if (i2 > i1 + 1)
	    {
	      for (i2 = i1, vp = up ; i2 < iMax && vp->chain == chain ; vp++, i2++)
		{
		  if (vp->read != myRead) continue ;
		  vp->chainX1 = chainX1 ;
		  vp->chainX2 = x2 ;
		  vp->chainA1 = chainA1 ;
		  vp->chainA2 = a2 ;
		  vp->chainAli = chainAli ;
		  vp->chainScore = chainScore ;
		}
	    }
	  if (read == myRead && chainScore - 8 * (i2 - i1) > bestScore)
	    { bestScore = chainScore -8 * (i2 - i1) ; bestAli = chainAli ; }
	  up = vp - 1 ;
	  i1 = i2 - 1 ;
	}
      if (0 && cleanUp)  // very bad on iRefSeq38 kills 170 perfect alignments
	{
	  for (i1 = i2 = 0, up = vp = arrp (aa, 0, ALIGN) ; i1 < iMax ; i1++, up++)
	    if (read != myRead || up->chainScore >= bestScore || (up->chainAli >= bestAli && up->chainScore >= bestScore - 100))
	      {
		if (vp < up) *vp = *up ;
		vp++ ; i2++ ;
	      }
	  iMax = arrayMax (aa) = i2 ;
	  iMax = alignLocateChains (bestAp, aa, myRead, 0) ;
	}
    }
 return iMax ;
} /* alignLocateChains */

/**************************************************************/

static void alignAdjustIntrons (const PP *pp, BB *bb, Array bestAp, Array aa, Array dna, int myRead)
{
  ALIGN *up, *vp, *wp ;
  int ii, jj, chromA = 0 ;
  Array dnaG = 0 ;

  /* eliminate included candidates */
  for (int ic = 1 ; ic < arrayMax (bestAp) ; ic++)
    {
      int k = array (bestAp, ic, int) ;
      if (!k) continue ;
      up = vp = arrp (aa, k - 1, ALIGN) ; 
      int chain = up->chain ;

      while (vp)
	{
	  wp = (vp[1].chain == chain ? vp + 1 : 0) ;
	  if (wp && vp > up && vp->x1 > wp->x1)
	    vp->chain = -1 ;
	  vp = wp ;
	}
    }

  int iMax = alignLocateChains (bestAp, aa, myRead, FALSE) ;
  for (int ic = 1 ; ic < arrayMax (bestAp) ; ic++)
    {
      int k = array (bestAp, ic, int) ;
      if (!k) continue ;
      up = vp = arrp (aa, k - 1, ALIGN) ; 
      int chain = up->chain ;
      int iv = k - 1, iw = iv + 1 ;
      if (up->chrom != chromA)
	{
	  int isUp = up->chrom & 0x1 ;
	  Array dnas = isUp ? pp->bbG.dnasR : pp->bbG.dnas ;
	  chromA = up->chrom ;
	  dnaG = arr (dnas, chromA >> 1, Array) ;
	}

      wp = (iv < iMax - 1 && vp[1].chain == chain ? vp + 1 : 0) ;
      while (iw < iMax && vp && wp)
	{	  
	  if (wp)
	    {
	      saIntronsOptimize (bb, vp, wp, dna, dnaG) ;
	      if (wp->chain == -1)   /* happens if the exons were merged */
		{
		  wp = (iw < iMax - 1 && wp[1].chain == chain ? wp + 1 : 0) ;
		  iw++ ;
		  continue ;
		}
	    }
	  vp = wp ; iv = iw ;
	  wp = (iv < iMax - 1 && vp[1].chain == chain ? vp + 1 : 0) ;
	  iw = iv + 1 ;
	}
    }

  /* clean up */
  for (ii = jj = 0, up = vp = arrp (aa, ii, ALIGN) ; ii < arrayMax (aa) ; up++, ii++)
    {
      if (up->chain > 0)
	{
	  if (vp < up) *vp = *up ;
	  jj++ ; vp++ ;
	}
    }
  arrayMax (aa) = jj ;
  
  for (int ii = 0, chain = 0 ; ii < arrayMax (aa) ; ii++)
    {
      up = arrayp (aa, ii, ALIGN) ; 
      if (up->chain != chain)
	{
	  chain = up->chain ;
	  vp = up ;
	  up->chainX1 = up->x1 ;
	  up->chainA1 = up->a1 ;
	}
      for (wp = vp ; wp <= up ; wp++)
	{
	  wp->chainX1 = vp->chainX1 ;
	  wp->chainX2 = up->x2 ;
	  wp->chainA2 = up->a2 ;
	  wp->chainAli = wp->chainX2 - wp->chainX1 + 1 ;
	}
    }
  
} /* alignAdjustIntrons */

/**************************************************************/
/**************************************************************/
/* create the spliced image of the read on the genome, fixing the introns and gaps */
static Array alignAdjustExonChainImage (const PP *pp, BB *bb, KEYSET ks, Array bestAp, Array aa, int myRead, Array dnaG, int nAli, ALIGN *zp, AC_HANDLE h0)
{
  AC_HANDLE h = ac_new_handle () ;
  Array dnaI = 0 ;

  ALIGN *vp, *up = arrp (aa, 0, ALIGN) ;
  int ii, iMax = arrayMax (aa) ;
  int ia = 0, da ;
  char *cp, *cq ;
  int jj = up->a1 > 100 ? 100 : up->a1 - 1 ;
  memset (zp, 0, sizeof(ALIGN)) ;
  jj = 0 ;
  zp->x1 = up->x1 ;
  zp->a1 = jj + 1 ;
  
  /* reconstruct the image of the transcript */
  nAli = nAli + 200 ;
  dnaI = arrayHandleCreate (nAli + 1, char, h0) ;
  array (dnaI, nAli, char) = 0 ; /* add a terminal zero */
  arrayMax (dnaI) = nAli ;
  
  keySet (ks, ia++) = up->a1 - jj ;
  cp = arrp (dnaI, 0, char) ;
  if (jj)
    {
      cp = arrayp (dnaI, jj, char) ;
      cp = arrp (dnaI, 0, char) ;
      cq = arrp (dnaG, up->a1 - 1 - jj, char) ;
      memcpy (cp, cq, jj) ;
      cp += jj ;
    }

  for (ii = 0, vp = up ; ii < iMax ; ii++, vp++)
    {
      da = vp->a2 - vp->a1 + 1 ;
      if (vp->chain == -1 || da < 1) continue ;
      keySet (ks, ia++) = vp->a1 - jj - 1 ;
      cp = arrayp (dnaI, jj + da + 64, char) ; /* make room */
      cq = arrp (dnaG, vp->a1 - 1 , char) ;
      cp = arrayp (dnaI, jj, char) ;
      memcpy (cp, cq, da) ;
      jj += da ;
      cp += da ;
      if (ii < iMax - 1)  /* try to adjust on gt_ag */ 
	{
	  int du0 = vp[1].x1 - vp->x2 - 1 ;
	  int da0 = vp[1].a1 - vp->a2 - 1 ;
	  int gap = 0, gap2 = 0, shift = 0 ;
	  if (du0 > 0)   /* t1840 problem */
	    {
	      const char *cq1 = arrp (dnaG, vp->a2 - 1, char) ;  /* last base of first exon */
	      const char *cr1 = arrp (dnaG, vp[1].a1 - 1, char) ; /* first base of second exon */
	      shift = du0 ;
	      
	      if (da0 - du0 > 20)  /* do not search for introns < 20 bases */
		{
		  for (gap2 = 0 ; gap2 <= 6 ; gap2++)
		    { /* try gaps of successive size 0, 1, -1, 2, -2 , 3 , -3 looking for gt-ag */
		      gap =  (1 - 2 * (gap2 & 0x1)) * (gap2 >> 1) ;
		      for (int pass = 0 ; gap <= du0 - shift && pass < 2 ; pass++)
			for (shift = -3 ; shift <= du0 + 3 ; shift++ )
			  {
			    if (pass == 0 && (shift < 0  || pass > du0)) continue ;
			    if (pass == 1 && (shift >= 0  && pass <= du0)) continue ;
			    const char *cq2 = cq1 + shift + 1 ; /* if shift == 0, first base of intron */
			    const char *cr2 = cr1 + shift - 1 - du0 - gap ; /* if !shift && !gap, last base of intron */ 
			    if (cq2[0] == G_  && cq2[1] == T_ && cr2[-1] == A_ && cr2[0] == G_)
			      goto foundTrueIntron ;
			  }
		    }
		}
	      shift = du0 ; gap = 0 ;  /* failed to locate a gt_ag */			
	    foundTrueIntron:
	      vp->x2 += shift ;  /* adjust the right coordinates of the first exon */
	      vp->a2 += shift ;
	      if (shift < 0)
		{  /* remove a few bases from the first exon */
		  jj += shift ;
		  cp += shift ;
		}
	      else if (shift > 0)
		{  /* copy a few more bases extending the first exon */
		  cp = arrayp (dnaI, jj + shift + 1, char) ; /* make room */
		  cp = arrayp (dnaI, jj, char) ;
		  memcpy (cp, cq1 + 1, shift)  ;
		  jj += shift ;
		  cp += shift ;
		}
	      vp[1].x1 += shift - du0 - gap ;  /* adjust the left coordinates of the second exon */
	      vp[1].a1 += shift - du0 - gap ; /* do not copy dna, this will be handled at the next iteration */
	    }
	}
      zp->x2 = vp->x2 ;
    }
  zp->a2 = jj ;
  arrayMax (dnaI) = jj ;
  vp-- ;
  int k = arrayMax (dnaG) - vp->a2 ;  /* number of bases available after the last exon */
  if (k > 100) k = 100 ;
  if (k < 0) k = 0 ;
  cp = arrayp (dnaI, jj+k, char) ; /* make room */
  if (k > 0)
    {
      cp = arrp (dnaI, jj, char) ;
      cq = arrp (dnaG, vp->a2 , char) ;
      memcpy (cp, cq, k) ;
    }
  arrayMax (dnaI) = jj + k ;  /* also if k == 0, otherwise the alignment would extend one base beyond the end of the target */
  /* do not clip here the first errors of the read: the caller applies alignClipErrorLeft, which takes errCost into account */
  ac_free (h) ;
  return dnaI ;
} /* alignAdjustExonChainImage */

/**************************************************************/

static void alignAdjustExonChainDo (const PP *pp, BB *bb, Array bestAp, Array aa, int myRead, Array dna, Array dnaG, Array errors, int nAli, int oldnErr, int maxJump, int maxJump2, BOOL isDown)
{
  AC_HANDLE h = ac_new_handle () ;
  ALIGN zp ;
  KEYSET ks = keySetHandleCreate (h) ;
  Array original = arrayHandleCopy (aa, h) ;
  Array dnaI = alignAdjustExonChainImage (pp, bb, ks, bestAp, aa, myRead, dnaG, nAli, &zp, h) ;
  /* realign */
  /* align the read on the genomic image of the transcript */
  int x1 = zp.x1 ;
  int x2 = zp.x2,  a2 = zp.a2 ;
  
  zp.errors = errors ;
  arrayMax (zp.errors) = 0 ;
  
  aceDnaDoubleTrackErrors (dna, &(zp.x1), &(zp.x2), TRUE   /* isDown = TRUE */
			   , dnaI, 0, &(zp.a1), &(zp.a2)
			   , 0, zp.errors, maxJump, -3, TRUE, 0) ; /* bio coordinates, extend right */
  if (zp.x2 < x2 - 50)
    {
      zp.x2 = x2 ; zp.a2 = a2 ;
      arrayMax (zp.errors) = 0 ;
      aceDnaDoubleTrackErrors (dna, &(zp.x1), &(zp.x2), TRUE   /* isDown = TRUE */ 
			       , dnaI, 0, &(zp.a1), &(zp.a2)
			       , 0, zp.errors, maxJump2, -1, FALSE, 0) ; /* bio coordinates, jump 8 but do not extend */
    }
  zp.nErr = arrayMax (zp.errors) ;
  alignClipErrorLeft (&zp, bb->errCost) ;
  alignClipErrorRight (&zp, bb->errCost) ;
  
  /* remap the fixed alignment in the alignment array */
  if (1 && ( zp.x1 < x1 + 10 && zp.x2 > x2 - 10 ))
    { /* success, otherwise stay on previous results */
      /* remap */
      int ii, iMax = arrayMax (aa) ;
      int ja ;
      ALIGN *vp, *up = arrp (aa, 0, ALIGN) ;
      
      for (vp = up, ja = 1, ii = 0 ; ii < iMax ; ii++, vp++)
	{
	  int dz = keySet (ks, ja)  ;
	  int j = 0 ;
	  int del = 0, ins = 0, sub = 0 ;
	  int da = vp->a2 - vp->a1 + 1 ;
	  if (vp->chain == -1 || da < 1) continue ;
	  if (vp->a1 > zp.a2 + dz)
	    { vp->chain = -1 ; continue ; }
	  if (ja == 1) { vp->a1 = zp.a1 + dz ; vp->x1 = zp.x1 ; }
	  if (ja == keySetMax (ks) - 1) { vp->a2 = zp.a2 + dz ; vp->x2 = zp.x2 ; }
	  
	  if (vp->errors)
	    arrayMax (vp->errors) = 0 ; 
	  for (int ie = 0 ; ie < arrayMax (zp.errors) ; ie++)
	    {
	      A_ERR *ep = arrp (zp.errors, ie, A_ERR) ;
	      int es = ep->iShort + 1 ;
	      int dx1 = 0 ;  
	      switch (ep->type)
		{  /* locate erroneous base */
		case INSERTION: dx1 = 0 ; break ;
		case INSERTION_DOUBLE: dx1 = 1 ; break ;
		case INSERTION_TRIPLE: dx1 = 2 ; break ;
		case TROU: dx1 = -1 ; break ;
		case TROU_DOUBLE: dx1 = -2 ; break ;
		case TROU_TRIPLE: dx1 = -3 ; break ;
		case 0: continue ;
		default : break ;
		}
	      if (es == vp->x1 && dx1 < 0)
		{ vp->a1 -= dx1 ; continue ; }
	      if (es + (dx1 < 0 ? 0 : dx1) >= vp->x1)
		{
		  if (es > vp->x2) break ;
		  if (! vp->errors)
		    vp->errors = arrayHandleCreate (8, A_ERR, bb->h) ;
		  A_ERR *eq = arrayp (vp->errors, j++, A_ERR) ;
		  *eq = *ep ;
		  ep->type = 0 ;  /* ep is consumed */
		  eq->iLong += dz ; 
		  switch (eq->type)
		    {
		    case INSERTION: ins++ ; break ;
		    case INSERTION_DOUBLE: ins += 2 ; break ;
		    case INSERTION_TRIPLE:  ins += 3 ; break ;
		    case TROU: del++ ; break ;
		    case TROU_DOUBLE:  del += 2 ; break ;
		    case TROU_TRIPLE: del += 3 ; break ;
		    case ERREUR: sub++ ; break ;
		    default : break ;
		    }
		}
	    }
	  int dd = (vp->x2 - vp->x1 + 1 + del) - (vp->a2 - vp->a1 + 1 + ins) ;
	  
	  if (dd)
	    {
	      if (dd > 0) vp->x2 -= dd ;
	      if (dd < 0) vp->a2 += dd ;
	    }
	  ja++ ;
	  vp->nErr = vp->errors ? arrayMax (vp->errors) : 0 ;
	}
    }
  else
    { /* reestablish previous coordinates */
      int ii, iMax = arrayMax (original) ;
      for (ii = 0 ; ii < iMax ; ii++)
	array (aa, ii, ALIGN) = array (original, ii, ALIGN) ;
      arrayMax (aa) = iMax ;
    }

  /* merge */
  if (1)
    {
      int ii, iMax = arrayMax (original) ;      
      ALIGN *vp, *up = arrp (aa, 0, ALIGN) ;
      
      for (ii = 0, vp = up ; ii < iMax - 1 ; ii++, vp++)
	if (vp[0].chain > 0 && vp[1].chain > 0 && vp[1].x1 == vp[0].x2 + 1 && vp[1].a1 == vp[0].a2 + 1)
	  {  /* this happens in rafia */
	    vp[0].x2 = vp[1].x2 ;
	    vp[0].a2 = vp[1].a2 ;
	    if (! vp[0].errors)
	      {
		vp[0].errors = vp[1].errors ;
		vp[0].nErr = vp[1].nErr ;
	      }
	    else if (vp[1].errors)
	      {
		int iMax = arrayMax (vp[0].errors), j, jMax = arrayMax (vp[1].errors) ;
		for (j = 0 ; j < jMax ; j++)
		  array (vp[0].errors, iMax + j, A_ERR) = array (vp[1].errors, j, A_ERR) ;
		vp[0].nErr = iMax + jMax ;
	      }
	    vp[0].donor = vp[0].donor ?  vp[0].donor : vp[1].donor ;
	    vp[0].acceptor = vp[0].acceptor ?  vp[0].acceptor : vp[1].acceptor ;
	    
	    vp[1].chain = -1 ;
	    vp[1].nErr = 0 ; vp[1].errors = 0 ;
	  }
    }
  
  /* cleanup */
  if (1)
    {
      int ii, jj, iMax = arrayMax (aa) ;
      ALIGN *vp, *up = arrp (aa, 0, ALIGN) ;

      for (up = vp = arrp (aa, 0, ALIGN), ii = jj = 0 ; ii < iMax ; ii++, vp++)
	if(vp->chain > 0)
	  {
	    if (jj < ii) up[jj] = up[ii] ;
	    jj++ ;
	  }
      arrayMax (aa) = jj ;
    }

  /* count errors */
  if (1)
    {
      int iMax = arrayMax (aa) ;
      ALIGN *vp = arrp (aa, 0, ALIGN) ;
      
      for (int ii = 0 ; ii < iMax ; ii++, vp++)
	{
	  vp->nErr = vp->nMID = 0 ;
	  if(vp->errors)
	    {
	      A_ERR *ep = 0 ;
	      int ieMax = arrayMax (vp->errors) ;
	      vp->nErr = vp->nMID = ieMax ;
	      for (int ie = 0 ; ie < ieMax ; ie++)
		{
		  ep = arrp (vp->errors, ie, A_ERR) ;
		  switch (ep->type)
		    {
		    case TROU_DOUBLE:
		    case INSERTION_DOUBLE:
		      vp->nMID++ ;
		      break ;
		    case TROU_TRIPLE:
		    case INSERTION_TRIPLE:
		      vp->nMID += 2 ;
		      break ;
		    default:
		      break ;
		    }
		}
	    }
	}
    }  
  
  ac_free (h) ;
  return ;
} /* alignAdjustExonChainDo */

/**************************************************************/
	      
static void alignAdjustExonChain (const PP *pp, BB *bb, Array bestAp, Array aa, int myRead, Array dna, Array errors, int maxJump, int maxJump2)
{
  ALIGN *up = arrayp (aa, 0, ALIGN) ;
  AC_HANDLE h1 = 0 ;  
  /* count all errors */
  int nErr = 0 ;
  int nAli = 0 ;
  int lnShort = arrayMax (dna) ;
  int ii = 0, iMax = arrayMax (aa) ;
  Array dnaG = 0 ;
  
  for (ii = 0, up = arrp (aa, 0, ALIGN) ; ii < 1 ; ii++, up++)
    {
      int chromA = up->chrom ;
      int isUp = chromA & 0x1 ;
      Array dnas = isUp ? pp->bbG.dnasR : pp->bbG.dnas ;
      dnaG = arr (dnas, chromA >> 1, Array) ;
    }

  for (ii = 0, up = arrp (aa, 0, ALIGN) ; ii < iMax ; ii++, up++)
    {
      int da = up->a2 - up->a1 ;
      up->nErr = up->errors ? arrayMax (up->errors) : 0 ;
      if (up->nErr) pushErrorsRight (up->errors, dna, dnaG) ;
      nErr += up->nErr ;
      nAli += da > 0 ? da + 1 : -da + 1 ;
    }

  up-- ;
  if (up->chainX1 == 1 && up->chainX2 == up->readLength && (iMax == 1 || nErr < 1))
    return ;
  if (! nErr && nAli >= lnShort)   /* elephant v88: >=,   v87:< was plain wrong*/
    return ;

  /* analyse and edit the chain */
  if (1) alignAdjustExonChainDo (pp, bb, bestAp, aa, myRead, dna, dnaG, errors, nAli, nErr,  maxJump, maxJump2, TRUE) ;
  
  ac_free (h1) ;  
} /* alignAdjustExonChain  */

/**************************************************************/

static void alignAdjustExons (const PP *pp, BB *bb, Array bestAp, Array aaa, int myRead, Array dna, int maxJump, int maxJump2)
{
  ALIGN *up, *vp ;
  AC_HANDLE h1 = ac_new_handle () ;
  Array aaOld = arrayHandleCopy (aaa, h1) ;
  Array aa = arrayHandleCreate (32, ALIGN, h1) ;
  Array errors = arrayHandleCreate (32, A_ERR, h1) ;
  
  arrayMax (aaa) = 0 ;
  alignLocateChains (bestAp, aaOld, myRead, FALSE) ;
  int icMax = arrayMax (bestAp) ; 

  for (int ic = 1 ; ic < icMax ; ic++)
    {
      /* create a chain specific array */
      int jj = 0, k = array (bestAp, ic, int) ;
      if (!k) continue ;
      k = k - 1 ;
      up = arrp (aaOld, k, ALIGN) ;
      int chain = up->chain ;
      int kMax = arrayMax (aaOld) ;
      arrayMax (aa) = 0 ;
      for ( jj = 0 ; k < kMax && up->chain == chain ; k++, up++)
	{
	  vp = arrayp (aa, jj++, ALIGN) ;
	  *vp = *up ;
	}

      /* analyse and edit the chain */
      if (1) alignAdjustExonChain (pp, bb, bestAp, aa, myRead, dna, errors, maxJump, maxJump2) ;

      /* collate the results in aaa */
      jj = arrayMax (aa) ;
      if (jj)
	{
	  k = arrayMax (aaa) ;
	  up = arrayp (aaa, k + jj - 1, ALIGN) ; /* make room */
	  up = arrayp (aaa, k, ALIGN) ;
	  vp = arrp (aa, 0, ALIGN) ;
	  if (1)
	    memcpy (up, vp, jj * sizeof (ALIGN)) ;
	  else
	    {
	      for (int j = 0 ; j < jj ; j++)
		array (aaa, k++, ALIGN) = array (aa, j, ALIGN) ;
	    }
	}
    }
  ac_free (h1) ;
  return ;
} /* alignAdjustExons */

/**************************************************************/
/**************************************************************/
/* dna2dna -i NM_182617.4.fasta -leftClipAt 1 -rightClipAt 381 -o toto
 * findIntronMates (Array aa, Array introns)
 * given candidate exons
 * we expect seed junctions to be very specific
 * in a given exon we expect only a single donor or acceptor seed
 * to be confirmed in another exon candidate
 * when a pair is found we can safely trim the candidate exon
 * and recompute its trimmed exact pattern of errors
 * before sending to alignSelectBestDynamicPath
 */
static int findIntronMates (const PP *pp, BB *bb, Array aa, BigArray introns)
{
  int ii, iMax = arrayMax (aa) ;
  int ne2a = 0, ne2d = 0 ;
  int nMask = 1 ;
  int errCost = bb->errCost ;
  long int jj = 0, jMax = introns ? bigArrayMax (introns) : 0 ;
  ALIGN *up, *up2 ;
  INTRONHIT *vp, *vp0 = jMax ? bigArrp (introns, 0, INTRONHIT) :  0 ;

  if (1) alignCheckSize (bb, aa) ;
  if (! jMax) return 0 ;
  if (0) return 0 ;
  if (jMax > 100)   return 0 ;
  AC_HANDLE h = ac_new_handle () ;
  BigArray e2d = bigArrayHandleCreate (2*iMax, HIT, h) ;
  BigArray e2a = bigArrayHandleCreate (2*iMax, HIT, h) ;
  KEYSET chromCounts = keySetHandleCreate (h) ;
  KEYSET e2introns = keySetHandleCreate (h) ;
  
  /* clean negative scores and duplicates */
  for (jj = ii = 0, up = arrp (aa, 0, ALIGN), up2 = up - 1 ; ii < iMax ; ii++, up++)
    {
      int ali = up->x2 - up->x1 + 1 ;
      up->score = ali - up->nErr * errCost ;
      if (jj &&
	  up->read == up2->read &&
	  up->chrom == up2->chrom &&
	  up->x1 >= up2->x1 &&
	  up->x2 <= up2->x2 &&
	  up->a1 >= up2->a1 &&
	  up->a2 <= up2->a2 &&
	  up->nErr >= up2->nErr 
	  )
	continue ;
      if (up->score > 0)
	{
	  up2++ ;  jj++ ;
	  if (up2 < up) *up2 = *up ;
	}
    }
  iMax = arrayMax (aa) = jj ;
  while (nMask < 31 && (1 << nMask) <= iMax + 1) nMask++ ;
  if (0) return 0 ;

  /* associate exons to donors and acceptors */
  for (ii = 0 ; ii < iMax ; ii++)
    {
      up = arrp (aa, ii, ALIGN) ;
      int chrom = up->chrom ;
      int read = up->read ;
      
      up->mateChrom = ii + 1 ; /* original numerotation */
      jj = 0 ;
      if (! jj)
	{
	  long int dj = jMax ;
	  jj = dj/2 ; vp = vp0 + jj ;
	  while ((dj >>= 1) > 0)
	    {
	      if (jj < 0)
		break ;
	      else if (jj >= jMax || vp0[jj].read > read)
		jj -= dj ;
	      else if (vp0[jj].read < read)
		jj += dj ;
	      else if (vp0[jj].chrom > chrom)
		jj -= dj ;
	      else if (vp0[jj].chrom < chrom)
		jj += dj ;
	      else if (vp0[jj].x1 > up->x2)
		jj -= dj ;
	      else if (vp0[jj].x1 < up->x1)
		jj += dj ;
	      else
		break ;
	    }
	}
      if (jj >= jMax || jj < 0 ||
	  vp0[jj].read != read ||
	  vp0[jj].chrom != chrom ||
	  vp0[jj].x1 > up->x2 + 1 ||
	  vp0[jj].x1 < up->x1 - 1
	  )
	continue ;
      for ( ; jj > 0 && vp0[jj].read == read && vp0[jj].chrom == chrom && vp0[jj].x1 > up->x1 - 1 ; jj--)
	;
      for (; jj < jMax ; jj++)
	{
	  vp = vp0 + jj ;

	  if (vp->read < read) continue ;
	  if (vp->read > read) break ;
	  if (vp->chrom < chrom) continue ;
	  if (vp->chrom > chrom) break ;
	  if (vp->x1 < up->x1) continue ;
	  if (vp->x1 > up->x2) break ;
	      if (vp->a1 <= up->a2  && vp->a1 > up->a1 && vp->x1 <= up->x2 && vp->x1 > up->x1 )
		{
		  HIT *hp = bigArrayp (e2d, ne2d++, HIT) ;
		  hp->a1 = ii ; hp->x1 = (int)jj ;
		  keySet (chromCounts, chrom)++ ;
		  // printf("Intron candidate chrom %d a1 %d a2 %d\n", vp->chrom, vp->a1, vp->a2) ;
		}
	      if (vp->a2 < up->a2 && vp->a2 >= up->a1 && vp->x2 < up->x2 && vp->x2 >= up->x1)
		{
		  HIT *hp = bigArrayp (e2a, ne2a++, HIT) ;
		  hp->a1 = ii ; hp->x1 = (int)jj ;
		  keySet (chromCounts, chrom)++ ;
		  // printf("Intron candidate chrom %d a1 %d a2 %d\n", vp->chrom, vp->a1, vp->a2) ;
		}
	}
    }
  
  int nChroms = 0, bestChrom = -1, maxCount = 0 ;
  int nc = keySetMax (chromCounts) ;
  if (! nc)
    goto done ;
  for (KEY c = 0, *ip = arrp (chromCounts, 0, KEY) ; c < nc ; c++, ip++)
    if (*ip)
      {
	nChroms++ ;
	if (*ip > maxCount)
	  { maxCount = *ip ; bestChrom = c ; }
      }

  /* evaluate the X zone mapping to the best chrom */
  int cX1 = 999999999 , cX2 = 0 ;
  for (int ii = 0 ; ii < iMax ; ii++)  
    {
      up = arrp (aa, ii, ALIGN) ;
      if (up->chain >= 0 && up->chrom == bestChrom)
	{
	  if (cX1 > up->x1) cX1 = up->x1 ;
	  if (cX2 < up->x2) cX2 = up->x2 ;
	}
    }
  
  /* clean all hits on chromosomes with too few introns in the same read zone */
  nc = 0 ;
  if (maxCount > 3)
    for (int ii = 0 ; ii < iMax ; ii++)  
      {
	up = arrp (aa, ii, ALIGN) ;
	int chrom = up->chrom ;
	int n = keySet (chromCounts, chrom) ;
	if (n == 0 && up->x2 <= cX2 + 10 && up->x1 >= cX1 - 10)
	  { nc++ ; if (1) up->chain = -1 ; }
    }
      
      /* associate pairs of exons */
  int ie2a = 0, ie2d = 0, jIntron = 0 ;
  for (ie2d = 0 ; ie2d < ne2d ; ie2d++)
    {
      HIT *xp = bigArrp (e2d, ie2d, HIT) ;
      int mate = 0, nMate = 0, nd = -1 ; /* number of recognized donors in this exon */
      int ii = xp->a1 ; /* my exon */
      up = arrp (aa, ii, ALIGN) ;
      if (up->mateA2)
	continue ;
      while (nd++, ie2d + nd < ne2d && xp[nd].a1 == xp[0].a1)
	{
	  /* can we find another exon corresponding to the acceptor */
	  for (ie2a = 0 ; ie2a < ne2a ; ie2a++)
	    {
	      HIT *yp = bigArrp (e2a, ie2a, HIT) ;
	      if (yp->x1 == xp[nd].x1 && yp->a1 != ii && (nMate+1) * nMask < 32)
		{ nMate++ ; mate = (mate << nMask) | (yp->a1 + 1) ; jIntron = yp->x1 ; }  /* common exon */
	    }
	}
      if (nMate >= 1 && nMate <= 32/nMask)
	{
	  up->mateA2 = mate ; keySet (e2introns, ii) = jIntron + 1 ;
	}
    }
  for (ie2a = 0 ; ie2a < ne2a ; ie2a++)
    {
      HIT *xp = bigArrp (e2a, ie2a, HIT) ;
      int mate = 0, nMate = 0, na = -1 ; /* number of recognized donors in this exon */
      int ii = xp->a1 ; /* my exon */
      up = arrp (aa, ii, ALIGN) ;
      if (up->mateA1)
	continue ;
      while (na++, ie2a + na < ne2a && xp[na].a1 == xp[0].a1)
	{
	  /* can we find another intron corresponding to the donor */
	  for (ie2d = 0 ; ie2d < ne2d ; ie2d++)
	    {
	      HIT *yp = bigArrp (e2d, ie2d, HIT) ;
	      if (yp->x1 == xp[na].x1 && yp->a1 != ii  && (nMate+1) * nMask < 32) 
		{ nMate++ ; mate = (mate << nMask) | (yp->a1 + 1) ; }  /* common exon */
	    }
	}
      if (nMate >= 1 && nMate <= 32/nMask)
	{
	  up->mateA1 = mate ; 
	}
    }
  /* clip reciprocal pairs */
  for (ii = 0 ; ii < iMax ; ii++)
    {
      up = arrp (aa, ii, ALIGN) ;
      if (up->mateA2 && up->mateA2 < (1 << nMask)) /* =>  (nMate2 == 1) */
	{
	  ALIGN *w1 = up, *w2 = arrp (aa, up->mateA2 -1, ALIGN) ;
	  if (w2->mateA1 == ii + 1) /* =>  (nMate1 == 1) */
	    { /* clip on the intron */
	      int jIntron = keySet (e2introns, ii) ;
	      if (jIntron > 0)
		{
		  INTRONHIT *wi = bigArrayp (introns, jIntron - 1, INTRONHIT) ;
		  if (0) { ALIGN *w0 = w1 ; w1 = w2 ; w2 = w0 ; }
		  if (w1->x1 < wi->x1 && w1->x2 > wi->x1)
		    {
		      int du = w1->x2 - wi->x1 ;
		      w1->x2 += -du ;
		      w1->a2 += -du ;
		      if (w1->nErr)
			{
			  A_ERR *ep = arrp (w1->errors, 0, A_ERR) ;
			  int ie, newMax, ieMax = arrayMax (w1->errors) ;
			  newMax = ieMax ;
			  for (ie = 0 ; ie < ieMax ; ie++, ep++)
			    {
			      if (ep->iShort + 1 > w1->x2)
				{ newMax = ie ; break ; }
			    }
			  if (newMax < ieMax)
			    {
			      for (ie = newMax, ep = arrp (w1->errors, ie, A_ERR) ; ie < ieMax ; ie++, ep++)
				{  /* count clipped indels because the dx - da must be modified (we used same du) */
				  switch (ep->type)
				    {
				    case TYPE80:
				    case AMBIGUE:
				    case ERREUR:
				      break ;
				    case TROU:
				      w1->a2 += -1 ;
				      break ;
				    case TROU_DOUBLE:
				      w1->a2 += -2 ;
				      break ;
				    case TROU_TRIPLE:
				      w1->a2 += -3 ;
				      break ;
				    case INSERTION:
				      w1->a2 += 1 ;
				      break ;
				    case INSERTION_DOUBLE:
				      w1->a2 += 2 ;
				      break ;
				    case INSERTION_TRIPLE:
				      w1->a2 += 3 ;
				      break ;
				    }
				}
			      w1->nErr = arrayMax (w1->errors) = newMax ;
			    }
			}
		    }
		  if (w2->x1 < wi->x2 && w2->x2 > wi->x2)
		    {
		      int du = wi->x2 - w2->x1 ;
		      w2->x1 += du ;
		      w2->a1 += du ;
		      if (w2->nErr)
			{ /* clip left errors, we assume there are no multiple indels in these positions DANGEROUS */
			  A_ERR *ep = arrp (w2->errors, 0, A_ERR) ;
			  int k = 0, ieMax = arrayMax (w2->errors) ;
			  for (int ie = 0 ; ie < ieMax ; ie++, ep++)
			    {
			      switch (ep->type)
				{
				case TYPE80:
				case AMBIGUE:
				case ERREUR:
				  if (ep->iShort + 1 < w2->x1)
				    k++ ;
				  break ;
				default:  /* indels are reported on a correct base */
				  if (ep->iShort + 1 <= w2->x1)
				    {
				      k++ ;
				      switch (ep->type)
					{
					case TYPE80:
					case AMBIGUE:
					case ERREUR:
					  break ;
					case TROU:
					  w2->a1 -= -1 ;
					  break ;
					case TROU_DOUBLE:
					  w2->a1 -= -2 ;
					  break ;
					case TROU_TRIPLE:
					  w2->a1 -= -3 ;
					  break ;
					case INSERTION:
					  w2->a1 -= 1 ;
					  break ;
					case INSERTION_DOUBLE:
					  w2->a1 -= 2 ;
					  break ;
					case INSERTION_TRIPLE:
					  w2->a1 -= 3 ;
					  break ;
					}
				      break ;
				    }
				}
			    }
			  if (k > 0)
			    {
			      ep = arrp (w2->errors, 0, A_ERR) ;
			      for (int ie = 0 ; ie < ieMax - k ; ie++, ep++)
				ep[0] = ep[k] ;
			      w2->nErr -= k ;
			      arrayMax (w2->errors) = w2->nErr ;
			    }
			}
		    }
		}
	    }
	}
    }
 done:
  if (1) alignCheckSize (bb, aa) ;
  ac_free (h) ;
  return nMask ;
} /* findIntronMates */

/**************************************************************/
/* Is the entropy of the bases [x1,x2] of the read below minEntropy
 *   The entropy can only increase if the sequence is extended,
 *   so for speed, in a long segment first try a few bases, they are usually sufficient
 */
static BOOL alignIsLowEntropy (Array dna, int x1, int x2, int minEntropy)
{
  int n = x2 - x1 + 1 ;
  int n1 = 2 * minEntropy + 8 ;
  const unsigned char *cp ;

  if (minEntropy <= 0)
    return FALSE ;
  if (x1 < 1 || n <= minEntropy) /* at most one unit per pair of consecutive bases */
    return TRUE ;
  cp = arrp (dna, x1 - 1, unsigned char) ;
  if (n > 2 * n1 && oligoEntropy (cp, n1, minEntropy) >= minEntropy)
    return FALSE ;
  return oligoEntropy (cp, n, minEntropy) < minEntropy ? TRUE : FALSE ;
} /* alignIsLowEntropy */

/**************************************************************/
/* Minimal aligned length and minimal score, without the class bonus, of an alignment of a read of length ln on a long or short target
 *   The short targets have their own limits, also in an ordinary library, otherwise the limits of the genome would reject the micro-RNAs
 * The user can set --minAli, --minScore on the long targets, --shortMinAli on the short targets
 * This is called for every chain: recognize the short targets by their number, do not look for their class in the dictionary
 */
static void alignLimits (const PP *pp, const BB *bb, int ln, int chrom, int *minAlip, int *minScorep)
{
  BOOL isShort = (chrom >> 1) >= (int) pp->bbG.lastBigSeq ? TRUE : FALSE ;
  int minAli, minScore ;

  if (isShort || bb->shortMode)
    { /* the whole read is not privileged */
      int m = saShortMinAli (pp, ln, isShort) ;
      minAli = ! isShort && pp->minAli > 0 ? pp->minAli : m ;
      minScore = ! isShort && pp->minScore > 0 ? pp->minScore : m ;
    }
  else
    {
      minAli = bb->runStat.p.minAli ;
      minScore = bb->minScore[0] ;
      if (minAli > ln)
	minAli = ln ;     /* accept a read completely aligned */
      if (pp->minScore <= 0 && minScore > ln - bb->errCost)
	minScore = ln - bb->errCost ;  /* by default, accept one error in a short read which is completely aligned */
    }
  *minAlip = minAli ;
  *minScorep = minScore ;
} /* alignLimits */

/**************************************************************/
/* Dynamic programming of path score */

static void alignSelectBestDynamicPath (const PP *pp, BB *bb, Array aaa, Array aa, Array dna, int chromA, Array dnaG, Array dnaGR, Array bestAp, int maxJump, int maxJump2, int nMask)
{
  AC_HANDLE h = 0 ;
  int ii, jj = 0, i1, i2, iMax ;
  ALIGN *up, *vp, *wp ;
  int i02 = 0 ;
  int chainAli = 0 ;
  int chainScore = 0 ;
  int bestChainScore = 0 ;
  int bestI1 = 0 ;
  int chain = 0 ;
  int maxIntron = pp->maxIntron ;
  Array aaNew = 0 ;
  int errCost = bb->errCost ;
  int bigErrCost = 4 ; /* errCost ; */
  int myRead = arrp (aa, 0, ALIGN)->read ;
  unsigned int mask = (1 << nMask) - 1 ;
  iMax = arrayMax (aa) ;

  /* create scores */
  if (iMax)
    {
      for (ii = jj = 0, up = vp = arrp (aa, 0, ALIGN) ; ii < iMax ; ii++, up++)
	{
	  int ali = up->x2 - up->x1 + 1 ;
	  int score = ali - up->nErr * errCost ;
	  
	  if (up->chain >= 0 && /* eliminated by find introns */
	      score > 0)
	    {
	      up->chain = 0 ;
	      up->chainScore = 0 ;
	      up->ali = ali ;
	      up->id = jj + 1 ;
	      up->score = up->ali - up->nErr * bigErrCost ;
	      if (vp < up) *vp = *up ;
	      if (1)
		{
		  wp = vp - 1 ;
		  if (jj == 0 || vp->chrom != wp->chrom || vp->a1 != wp->a1 || vp->a2 != wp->a2 || vp->x1 != wp->x1 || vp->x2 != wp->x2)
		    {
		      vp++ ; jj++ ;
		    }
		  else if (jj)
		    {
		      if (vp->donor && ! wp->donor)
			wp->donor = vp->donor ;
		      if (vp->acceptor && ! wp->acceptor)
			wp->acceptor = vp->acceptor ;
		      }
		}
	    }
	}
    }

  iMax = arrayMax (aa) = jj ;
  if (! iMax) return ;
  
  /* for each exon moving left to right, construct the chains */
  i2 = 0 ; vp = arrp (aa, 0, ALIGN) ; /* preposition */
  
  if (0 && bb->lane == 169 && myRead == 41873)
    invokeDebugger() ;

  for (i1 = 0, up = arrp (aa, 0, ALIGN) ; i1 < iMax ; i1++, up++)
    {
      int chrom = up->chrom ;
      int x1 = up->x1 ;
      int x2 = up->x2 ;
      int a1 = up->a1 ;
      int a2 = up->a2 ;
      int bestPrevious = 0 ;
      int bestPreviousScore = 0 ;
      int bestPreviousAli = 0 ;
      BOOL isDown = ! (chrom & 0x1) ;
      BOOL foundI2 = FALSE ;
      isDown = TRUE ;
      i2 = i02 ; vp = i2 < iMax ? arrp (aa, i2, ALIGN) : 0 ; /* preposition */
      for (foundI2 = FALSE ; pp->splice && i2 < iMax ; i2++, vp++)
	{
	  if (i1 == i2)
	    continue ;
	  if (vp->chrom > chrom || (vp->chrom == chrom && vp->x1 > x2 - maxJump2))
	    break ;
	  if (vp->chrom < chrom || vp->x2 < x1 - maxJump2)
	    {
	      if (!foundI2) i02 = i2 + 1 ;
	      continue ;
	    }  
	  foundI2 = TRUE ;
	  if (up->x2 > vp->x1 && up->mateA1 > 0)
	    {
	      unsigned int id = up->mateA1 ;
	      BOOL ok = FALSE ;
	      while (!ok && (id & mask))
		{
		  if ((id & mask) == vp->mateChrom)
		    ok = TRUE ;
		  id >>= nMask ;
		}
	      if (! ok)
		continue ;
	    }

	  if (vp->chrom == chrom
	      && vp->x2 >= x1 - 8 && vp->x2 < x2 && vp->x1 < x2
	      &&
	      (
	       ( isDown && vp->a1 < a2 && vp->a2 + maxIntron > a1 && vp->a2 - vp->x2 < a1 - x1 + maxJump2) ||
	       ( ! isDown && vp->a1 > a2 && vp->a2 - maxIntron < a1 && vp->a2 + vp->x2 > a1 + x1  - maxJump2)
	       )
	      )
	    {
	      int dx = vp->x2 - x1 + 1 > 0 ? vp->x2 - x1 + 1 : 0 ;
	      int intron = (a1 - x1) - (vp->a2 - vp->x2) ;
	      /* A chance match overlapping the end of an exon could gain a few bases via a false intron,
	       * and the A-rich end of a transcript, or a polyA tail, has many matches in the genome, whatever its length,
	       * hence each side of an intron must bring new bases with an entropy of at least MINNEWEXON, unless this is a known intron
	       * if vp is not the first exon, the left side was already verified
	       */
	      if (intron >= 20 && up->mateA1 == 0 && ! up->acceptor && ! vp->donor &&
		  (alignIsLowEntropy (dna, x1 + dx, x2, MINNEWEXON) ||
		   (! vp->previous && alignIsLowEntropy (dna, vp->x1, vp->x2 - dx, MINNEWEXON))
		   )
		  )
		continue ;
	      if (vp->chainScore - dx > bestPreviousScore)
		{
		  bestPreviousScore = vp->chainScore - dx ;
		  bestPreviousAli = vp->chainAli - dx ;
		  bestPrevious = i2 + 1 ;
		}
	      }
	}
      
      up->chainScore = up->score + bestPreviousScore ;
      up->chainAli = up->ali + bestPreviousAli ;
      up->previous = bestPrevious ;
      if (up->chainScore > bestChainScore)
	{
	  bestChainScore = up->chainScore ;
	  bestI1 = i1 ;
	}
    }
  
  /* attribute a chain number recursivelly to the best paths */
  chain = 0 ;
  i1 = bestI1 ;
  h = ac_new_handle () ;
  aaNew = arrayHandleCreate (iMax, ALIGN, h) ;

  while (bestChainScore > 0)
    {
      /* find the top of the chain */
      up = arrp (aa, bestI1, ALIGN) ;
      chainScore = up->score ;
      chainAli = up->ali ;
      while (up->previous)
	{
	  vp = arrp (aa, up->previous - 1, ALIGN) ;
	  vp->next = up->id ;
	  int dx = vp->x2 - up->x1 + 1 ;
	  chainScore += vp->score + (dx> 0 ? -dx : 0) ;
	  chainAli += vp->ali + (dx> 0 ? -dx : 0) ;

	  i1 = up->previous ;
	  up = vp ;
	}
      /* register this chain in aaNew, kill it in aa */
      chain++ ;
      int j0 = 0, jj = arrayMax (aaNew) ;
      array (bestAp, chain, int) = jj ;  /* best chain */
      wp = 0 ;
      while (up)
	{
	  up->chainScore =  chainScore ;
	  up->chainAli =  chainAli ;
	  vp = arrayp (aaNew, jj++, ALIGN) ;
	  *vp = *up ;
	  
	  vp->id = jj ;
	  if (j0)
	    {
	      vp[-1].next = jj ;
	      vp->previous = j0 ;
	    }
	  else
	    {
	      wp = vp ;
	      wp->chainX1 = up->x1 ;
	    }
	  j0 = jj ;
	  up->chain = vp->chain = chain ;
	  wp->chainX2 = vp->x2 ;
	  up = (up->next ? arrayp (aa, up->next - 1, ALIGN) :0) ;
	}
      /* filter on chainX1/chainX2 */
      BOOL ok = TRUE ;
      int chainDx = wp->chainX2 - wp->chainX1 + 1 ;
      int readLn = arrayMax (arr(bb->dnas, wp->read, Array)) ;
      int minAli, minScore ;
      alignLimits (pp, bb, readLn, wp->chrom, &minAli, &minScore) ;
      /* reject this chain before comparing it to the next ones, a polyA may otherwise mask the correct alignment */
      if (chainDx < minAli ||
	  alignIsLowEntropy (dna, wp->chainX1, wp->chainX2, saMinEntropy (pp, minAli, readLn))
	  )
	ok = FALSE ;
      for (int ic = 1 ; ok && ic < chain ; ic++)
	{
	  int iw = arr (bestAp, ic, int) ;
	  up = arrp (aaNew, iw, ALIGN) ;
	  int z1 = (up->chainX1 > wp->chainX1 ? up->chainX1 : wp->chainX1) ;
	  int z2 = (up->chainX2 < wp->chainX2 ? up->chainX2 : wp->chainX2) ;
	  int dz = z2 - z1 ;
	  int du = up->chainX2 - up->chainX1 ;
	  int dw = wp->chainX2 - wp->chainX1 ;
	  int tc = wp->targetClass ;
	  if (
	      (2 * dz > du || 2 * dz > dw) /* significant overlap */
	      && (up->chainScore > 2 * wp->chainScore   || up->chainScore > wp->chainAli + pp->bonus[tc] * bb->errCost) /* 10: allow for class bonus */
	      )
	    ok = FALSE ;
	}
      if (! ok)
	{  /* destroy this chain in aaNew */
	  int iw = arr (bestAp, chain, int) ;
	  arrayMax (aaNew) = iw ;
	  arrayMax (bestAp) = chain ;
	  chain-- ;

	  /* flag the bad chain */
	  up = arrp (aa, bestI1, ALIGN) ;
	  up->chain = -1 ;
	  while (up->previous)
	    {
	      up = arrp (aa, up->previous - 1, ALIGN) ;
	      up->chain = -1 ;
	    }	  
	}
      
      /* edit the score of the other exons
       * and look for new best score
       * this applies even for destroyed chains 
       */
      bestI1 = 0 ;
      bestChainScore = 0 ;
      for (i1 = 0, up = arrp (aa, 0, ALIGN) ; i1 < iMax ; i1++, up++)
	{
	  if (up->chain) /* allready used */
	    continue ;
	  if (up->previous && (vp = arrp (aa, up->previous - 1, ALIGN)) && !vp->chain)
	    up->chainScore = up->score + vp->chainScore ;
	  else
	    { up->chainScore = up->score ; up->previous = 0 ; } /* disconnect */
	  if (up->chainScore > bestChainScore)
	    { bestChainScore = up->chainScore ; bestI1 = i1 ; }
	}
    }

  /* transfer the sorted chains back in aa */
  iMax = arrayMax (aaNew) ;
  if (iMax)
    for (i1 = i2 = 0, up = arrp (aaNew, 0, ALIGN) ; i1 < iMax ; i1++, up++)
      {
	if (up->chain > 0)
	  {
	    vp = arrp (aa, i2++, ALIGN) ;
	    *vp = *up ;
	  }
      }
  iMax =   arrayMax (aa) = i2 ;
  arrayMax (bestAp) = 0 ;
  if (iMax)
    for (i1 = i2 = jj = 0, up = vp = arrp (aa, 0, ALIGN) ; i1 < iMax ; i1++, up++)
      {
	if (1)
	  {
	    if (vp < up) *vp = *up ;
	    if (vp->chain > jj)
	      {
		jj = vp->chain ;
		array (bestAp, jj, int) = i2 ;
	      }
	    vp++ ; i2++ ;
	  }
      }
  iMax = arrayMax (aa) = i2 ;      /* readjust */
  
  /* adjust introns and scores
   * both operations need to know the genome 
   */
  
  /* locate the chains */
  iMax = alignLocateChains (bestAp, aa, myRead, FALSE) ;

  if (iMax)
    {
      int dnaLn = arrayMax (dna) ;
      /* adjust introns */
      if (1) alignCheckSize (bb, aa) ;
      if (1) alignAdjustIntrons (pp, bb, bestAp, aa, dna, myRead) ;
      if (1) alignCheckSize (bb, aa) ;
      /* adjust exons */
      iMax = alignLocateChains (bestAp, aa, myRead, TRUE) ;
      if (1) alignAdjustExons (pp, bb, bestAp, aa, myRead, dna, maxJump, maxJump2) ;
      if (1) alignCheckSize (bb, aa) ;
      iMax = alignLocateChains (bestAp, aa, myRead, TRUE) ;
      
      /* Compute the clean chain score */
      bestChainScore = 0 ;
      for (int ic = 1 ; ic < arrayMax (bestAp) ; ic++)
	{
	  ii = array (bestAp, ic, int) ;
	  if (ii < 1) continue ;
	  ii-- ;
	  up = arrp (aa, ii, ALIGN) ; 
	  
	  int tc = up->targetClass ;
	  int chain = up->chain ;
	  int chainX1 = up->x1 ;
	  int chainX2 = up->chainX2 ;
	  
	  int chainAli = up->chainAli = 0 ;
	  int chainErr = up->chainErr = 0 ;
	  int chainMID = up->chainMID = 0 ;
	  int chainScore = pp->bonus[tc] * bb->errCost ;
	  int chainA1 = up->a1 ;
	  int chainA2 = up->a2 ;
	  
	  for (vp = up, jj = ii ; jj < iMax && vp->chain == chain ; jj++, vp++)
	    {
	      vp->ali = vp->x2 - vp->x1 + 1 ;
	      vp->score = vp->ali - errCost * vp->nErr ;
	      if (vp->score < -10)
		continue ;
	      chainX2 = vp->x2 ;
	      chainAli += vp->ali ;
	      chainErr += vp->nErr ;
	      chainMID += vp->nMID ;
	      chainScore += vp->score ;
	      
	      if (chainA1 > vp->a1) chainA1 = vp->a1 ;
	      if (chainA1 > vp->a2) chainA1 = vp->a2 ;
	      if (chainA2 < vp->a1) chainA2 = vp->a1 ;
	      if (chainA2 < vp->a2) chainA2 = vp->a2 ;
	      
	    }
	  if (chainAli > dnaLn)
	    chainAli = dnaLn ;

	  /* filter, the bonus does not count */
	  int minAli, minScore ;
	  alignLimits (pp, bb, dnaLn, up->chrom, &minAli, &minScore) ;
	  if (chainScore - pp->bonus[tc] * bb->errCost < minScore ||
	      chainAli < minAli ||
	      chainErr > pp->errMax ||
	      100 * chainAli < pp->minAliPerCent * dnaLn ||
	      100 * chainErr > pp->errRateMax * chainAli ||
	      (pp->errMax == ERRMAXMAX && chainErr > 1 && dnaLn < 50)    /* user can override our minimal quality */
	      )
	    chainScore = chainAli = chainErr = chainMID = 0 ;
	  
	  if (bestChainScore < chainScore)
	    bestChainScore = chainScore ;
	  
	  /* set the chain values in all exons */
	  if (up->a1 > up->a2)
	    { int dummy = chainA1 ; chainA1 = chainA2 ; chainA2 = dummy ; messcrash ("a1> a2"); }
	  for (vp = up, jj = ii ; jj < iMax && vp->chain == chain ; jj++, vp++)
	    {
	      vp->chainScore = chainScore ;
	      vp->chainAli = chainAli ;
	      vp->chainErr = chainErr ;
	      vp->chainMID = chainMID ;
	      vp->chainX1 = chainX1 ;
	      vp->chainX2 = chainX2 ;
	      vp->chainA1 = chainA1 ;
	      vp->chainA2 = chainA2 ;
	    }
	  up = vp - 1 ; ii = jj - 1 ;
	}
    }
  
  /* clean up the destroyed chains and adjust the chain numbers */
  iMax = arrayMax (aa) ;

  if (iMax)
    {
      arraySort (aa, saAlignOrder) ;
      
      int newChain = 0 ;
      for (i1 = i2 = chain = 0,  up = vp = arrp (aa, 0, ALIGN) ; i1 < iMax ; i1++, up++)
	{
	  if (up->chain && up->chainScore > 0 && up->score > -10)
	    {
	      int k = 0 ;
	      if (1)
		{
		  for (int i3 = 1 ; up->score && i3 <= newChain ; i3++)
		    {
		      wp = arrp (aa, arr (bestAp, i3, int), ALIGN) ;
		      if (wp->chainScore > up->chainScore)
			{
			  int z1 = (up->chainX1 > wp->chainX1 ? up->chainX1 : wp->chainX1) ;
			  int z2 = (up->chainX2 < wp->chainX2 ? up->chainX2 : wp->chainX2) ;
			  int dz = z2 - z1 ;
			  int du = up->chainX2 - up->chainX1 ;
			  int dw = wp->chainX2 - wp->chainX1 ;
			  
			  if  (2 * dz > du || 2 * dz > dw) /* significant overlap */
			    {
			      int c = up->chain ;
			      for (wp = up ; i1 < iMax && wp->chain == c ; wp++)
				{ k++ ; wp->chainScore = wp->chain = wp->score = 0 ; }
			      i1 += k - 1 ; up += k - 1 ;
			    }
			}
		      
		    }
		  if (up->score)
		    {
		      int c = up->chain ;
		      newChain++ ;
		      array (bestAp, newChain, int) = i2 ;
		      for (wp = up ; i1 < iMax && wp->chain == c ; wp++)
			if (wp->score)
			  {
			    wp->chain = newChain ;
			    if (vp < wp) *vp = *wp ;
			    
			    i2++ ; vp++ ;
			    i1++ ; up++ ;
			  }
		      i1-- ; up-- ;
		    }		
		}
	    }
	}
      arrayMax (bestAp) = newChain ? newChain + 1 : 0 ;
      arrayMax (aa) = i2 ;
    }
  
  /* register the alignments */
  int kMax = arrayMax (aaa) ;
  iMax = arrayMax (aa) ;
  if (iMax)
    {
      up = arrp (aa, 0, ALIGN) ;
      /*   bitSet (bb->isAligned, up->read) ; */
      for (ii = 0 ; ii < iMax ; ii++, up++)
	{
	  if (up->chainScore > -10)
	    {
	      vp = arrayp (aaa, kMax++, ALIGN) ;
	      *vp = *up ;
	      if (up->a1 < 0) messcrash ("bad value in bestDynamicPath") ;
	      if (up->a2 < 0) messcrash ("bad value in bestDynamicPath") ;
	      /* mate variables meant: intron pairing
	       * later they will mean read pairing
	       * so they must be cleaned
	       */
	      vp->mateChrom = vp->mateA1 = vp->mateA2 = 0 ;
	      vp->nChains = arrayMax (bestAp) ;
	    }
	}
    }
  ac_free (h) ;
  
  return ;
} /* alignSelectBestDynamicPath */

/**************************************************************/

static char *flipFeet (char *feet)
{
  char buf[6] ;
  memcpy (buf, feet, 6) ;
  feet[0] = ace_lower(complementLetter(buf[4])) ;
  feet[1] = ace_lower(complementLetter(buf[3])) ;
  feet[3] = ace_lower(complementLetter(buf[1])) ;
  feet[4] = ace_lower(complementLetter(buf[0])) ;
  return feet ;
}
  
/**************************************************************/
/* Establish chain scores, select best */
static void  alignDoRegisterOnePair (const PP *pp, BB *bb, BigArray aaa, Array aa, int read, Array bestAp, ADAPTORS *adaptors)
{
  ALIGN *ap, *vp ;
  int ii, iMax ;
  int nChains = 0 ;
  char allTc[256] ;
  Array dna = 0, dna1 = 0, dna2 = 0 ;
  int chromA = 0 ;
  Array dnaG = 0, dnaGR = 0 ;
  int read1 = read & (~0x1) ;
  int read2 = read | 0x1 ;
  int dnaLength = 0 ;
  
  arraySort (aa, saAlignOrder) ;
  dna1 = arr (bb->dnas, read1, Array) ;
  dna2 = read2 < arrayMax(bb->dnas) ? arr (bb->dnas, read2, Array) : 0 ;
  
  /* format the overhangs, possibly editing the scores*/
  iMax = arrayMax (aa) ;
  if (iMax)
    for (ii = 0, ap = arrp (aa, ii, ALIGN) ; ii < iMax ; ii++, ap++)
      if (read == ap->read)
	{
	  dna = ap->read & 0x1 ? dna2 : dna1 ;
	  ap->next = 0 ; /* now used to flag repeated genes */
	  ap->leftClip = 0 ; /* the jump5 bases are already removed by the parsers */
	  ap->rightClip = arrayMax (dna) ;
	  int mult = bb->multiplicity ? arr (bb->multiplicity, read1, int) : 1 ;
	  if (ap->x1 > 1 && ap->x1 == ap->chainX1)
	    {
	      if (ap->chrom != chromA)
		{
		  chromA = ap->chrom ;
		  dnaG = arr (pp->bbG.dnas, chromA >> 1, Array) ;
		  dnaGR = arr (pp->bbG.dnasR, chromA >> 1, Array) ;
		  dnaLength = arrayMax (dnaG) ;
		}
	      ap->leftClip = alignFormatLeftOverhang (pp, bb, ap, dna, dnaG, dnaGR, adaptors, ii, mult) ;
	      
	    }
	  if (ap->x2 == ap->chainX2 && ap->x2 < arrayMax (dna))	
	    {
	      if (ap->chrom != chromA)
		{
		  chromA = ap->chrom ;
		  dnaG = arr (pp->bbG.dnas, chromA >> 1, Array) ;
		  dnaGR = arr (pp->bbG.dnasR, chromA >> 1, Array) ;
		  dnaLength = arrayMax (dnaG) ;
		}
	      ap->rightClip = alignFormatRightOverhang (pp, bb, ap, dna, dnaG, dnaGR, adaptors, ii, iMax, mult) ;
	    }
	}

  /* create rafias == merge colinear chains as a  single chain with bubbles */
  arraySort (aa, saRafiaOrder) ;
  iMax = alignLocateChains (bestAp, aa, read, FALSE) ;
  BOOL clean = TRUE ;
  if (arrayMax (bestAp) > 2)
    {
      int di1 = 1, di2 = 0 ;
      iMax = arrayMax (aa) ;
      clean = FALSE ;
      for (int i1 = 0 ; i1 < iMax ; i1 += di1)
	{
	  ALIGN *ap1 = arrp (aa, i1, ALIGN) ;
	  int chain1 = ap1->chain ;
	  /* locate the while chain [i1, i1 + di1[ */
	  for (di1 = 1 ; i1 + di1 < iMax && ap1[di1].chain == chain1 ; di1++)
	    ;
	  /* locate the next chain on the same chromosome */
	  if (i1 + di1 >= iMax)
	    continue ;
	  ALIGN *ap2 = ap1 + di1 ;
	  if (ap2->chrom != ap1->chrom)
	    continue ;

	  int chain2 = ap2->chain ;
	  for (di2 = 0 ; i1 + di1 + di2 < iMax && ap2[di2].chain == chain2 ; di2++)
	    ;
	  int du = ap1->chainX2 - ap2->chainX1 + 1 ;  /* if > 0, there is a double cover */
	  int da = ap1->chainA2 - ap2->chainA1 + 1 ;
	  int da2 = ap2->chainX2 - ap1->chainX1 + 1 ;
	  
	  if (1)
	    {  /* without this code, we have errors with the miRs */
	      if (da2  <= ap1->chainAli + 5)
		continue ;  // we do not gain enough to justify a rafia
	      if (da2  <= ap2->chainAli + 5)
		continue ;  // we do not gain enough to justify a rafia
	      if (da > 0 && du >= ap1->chainAli)
		{ /* kill chain ap1 */
		  for (int i = 0 ; i < di1 ; i++)
		    {
		      ap1[i].chain = -1 ;
		      ap1[i].score = ap1[i].chainScore = 0 ;
		    }
		  continue ;
		}
	      if (da < 0 && du >= ap1->chainAli)
		{ /* keep both as independant rafia, happens for a XR mir */
		  continue ;
		}
	    }

	  if (/* da > 0 && */ da < 1<<20  && du < 100)
	    {
	      int newChainScore = ap1->chainScore + ap2->chainScore ;
	      int newChainAli = ap1->chainAli + ap2->chainAli ;
	      int newChainErr = ap1->chainErr+ ap2->chainErr ;
	      int newChainMID = ap1->chainMID + ap2->chainMID ;

			      
	      if (du > 0) /* clip the tail of ap1 */
		{
		  ap1[di1-1].x2 -= du ;
		  ap1[di1-1].a2 -= du ;
		  newChainScore -= du ;
		  newChainAli -= du ;
		}
	      for (int i = 0 ; i < di1 ; i++)
		{
		  ap1[i].chainScore = newChainScore ;
		  ap1[i].chainErr = newChainErr ;
		  ap1[i].chainAli = newChainAli ;
		  ap1[i].chainMID = newChainMID ;
		  
		  ap1[i].chainX2 = ap2->chainX2 ;
		  ap1[i].chainA2 = ap2->chainA2 ;
		}
	      for (int i = 0 ; i < di2 ; i++)
		{
		  ap2[i].chain = ap1->chain ;
		  ap2[i].chainScore = newChainScore ;
		  ap2[i].chainErr = newChainErr ;
		  ap2[i].chainAli = newChainAli ;
		  ap2[i].chainMID = newChainMID ;
		  
		  ap2[i].chainX1 = ap1->chainX1 ;
		  ap2[i].chainA1 = ap1->chainA1 ;
		}
	      di1 = 0 ; /* we want to iterate on the same chain1 to catch a possible third element */
	    }
	}
    }
  
  /* eliminate major overlaps  */
  arraySort (aa, saAlignOrder) ;
  iMax = alignLocateChains (bestAp, aa, read, FALSE) ;
  
  if (arrayMax (bestAp) > 2)
    for (int ic1 = 0 ; ic1 < arrayMax (bestAp) ; ic1++)
      {
	int k1 = array (bestAp, ic1, int) ;
	if (! k1) continue ;
	ALIGN *ap1 = arrp (aa, k1 - 1, ALIGN) ;
	for (int ic2 = 0 ; ic2 < arrayMax (bestAp) ; ic2++)
	  {
	    int k2 = array (bestAp, ic2, int) ;
	    if (! k2) continue ;
	    ALIGN *ap2 = arrp (aa, k2 - 1, ALIGN) ;
	    
	    int z1 = (ap1->chainX1 > ap2->chainX1 ? ap1->chainX1 : ap2->chainX1) ;
	    int z2 = (ap1->chainX2 < ap2->chainX2 ? ap1->chainX2 : ap2->chainX2) ;
	    int dz = z2 - z1 ;
	    int du = ap1->chainX2 - ap1->chainX1 ;
	    int dv = ap2->chainX2 - ap2->chainX1 ;
	    
	    if (2 * dz > du || 2 * dz > dv) /* significant overlap */
	      {
		ALIGN *ap3 = 0 ;
		int k3, chain3 ;
		clean = FALSE ;
		if (ap1->chainScore < ap2->chainScore)
		  { ap3 = ap1 ; k3 = k1 ; } /* kill ap1 */
		else if (ap1->chainScore > ap2->chainScore)
		  { ap3 = ap2 ; k3 = k2 ; } /* kill ap2 */
		else /* is echo */
		  ap2->next = 1 ;
		if (ap3)
		  {
		    chain3 = ap3->chain ;
		    for ( ; k3 < iMax && (ap3->chain == -1 || ap3->chain == chain3) ; k3++)
		      ap3->chain = -1 ;
		  }
	      }
	  }
      }
  if (! clean)
    iMax = alignLocateChains (bestAp, aa, read, FALSE) ;



  /* global statistics */
  /* stranding : once per target class */
  /* increase the block stats */
  int mult = bb->multiplicity ? arr (bb->multiplicity, read, int) : 1 ;
  nChains = 0 ;
  if (arrayMax (bestAp))
    {
      BOOL isComplex = FALSE ;
      nChains = 0 ;
      memset (allTc, 0, sizeof (allTc)) ;
      
      ap = 0 ;
      for (int ic = 1 ; ic < arrayMax (bestAp) ; ic++)
	{
	  int k = array (bestAp, ic, int) ;
	  if (! k) continue ;
	  vp = arrp (aa, k - 1, ALIGN) ;
	  if (! vp->chainScore) continue ;
	  if (vp->chain <= 0) continue ;
	  int tc = vp->targetClass ;
	  if (read == vp->read)
	    {
	      if (! ap)
		{
		  ap = vp ;
		  bb->nAli+= mult ;
		  bb->runStat.nAlignments += mult ;
		  bb->runStat.nMultiAligned[0] += mult ;
		  nChains = 1 ;
		  array (bb->runStat.alignedLengthDistribution, ap->chainAli, long int) += mult ;
		  if (ap->chainErr == 0 && ap->leftClip + ap->chainAli >= ap->rightClip)
		    {
		      bb->runStat.nPerfectReads += mult ;
		      if (0) printf("ISPERFECT chainErr %d chainAli %d left %d right %d %s\n"
			     , ap->chainErr, ap->chainAli, ap->leftClip, ap->rightClip
			     , dictName (bb->dict, ap->read >> 1)
			     ) ;
		    }
		  else
		    if (0) printf("NOTPERFECT chainErr %d chainAli %d left %d right %d %s\n"
			   , ap->chainErr, ap->chainAli, ap->leftClip, ap->rightClip
			   , dictName (bb->dict, ap->read >> 1)
			   ) ;
		}
	      else if (vp->next)
		{ nChains++ ; bb->runStat.nAlignments += mult ; continue ; }
	      else
		isComplex = TRUE ;

	      bb->runStat.nBasesAlignedPerTargetClass[0] += mult * vp->chainAli ;
	      bb->runStat.nErr += vp->chainErr * mult ;
	      bb->runStat.nMID += vp->chainMID * mult ;
	      bb->aliDx += vp->chainAli * mult ;
	      bb->aliDa += vp->chainAli * mult ;
	      if (vp->read & 0x1)
		{
		  bb->runStat.nBaseAligned2 += vp->chainAli * mult ;
		}
	      else
		{
		  bb->runStat.nBaseAligned1 += vp->chainAli * mult ;
		}

	      if (read == vp->read && nChains == 1)
		{
		  Array dna = (vp->read & 0x1) ? dna2 : dna1 ;
		  unsigned char *cq = arrp (dna, 0, unsigned char) ;
		  for (int i = vp->x1 - 1 ; i < vp->x2 ; i++)
		    bb->runStat.p.aligned_NATGC[natgc[(int)cq[i]]] += mult ;
		}
	      
	      if (! allTc[tc])
		{
		  allTc[tc] = 1 ;
		  if ( (ap->chrom & 0x1) ^ (ap->read & 0x1))
		    {
		      bb->runStat.RR[0] += (allTc[0] == 0 ? mult : 0) ;
		      bb->runStat.RR[tc] += mult ;
		      bb->runStat.BR[0] += (allTc[0] == 0 ? vp->chainAli * mult : 0) ;
		      bb->runStat.BR[tc] += vp->chainAli * mult ;
		    }
		  else
		    {
		      bb->runStat.RF[0] += (allTc[0] == 0 ? mult : 0) ;
		      bb->runStat.RF[tc] += mult ;
		      bb->runStat.BF[0] += (allTc[0] == 0 ? mult * vp->chainAli : 0) ;
		      bb->runStat.BF[tc] += vp->chainAli * mult ;
		    }
		  allTc[0]= 1 ;
		}
	    }
	}
      if (nChains)
	bb->runStat.nMultiAligned[nChains > 10 ? 10 : nChains] += mult ;
      if (isComplex)
	bb->runStat.nComplexReads += mult ;
    }
  
  
  /* register the introns */
  int intronMaxOld = arrayMax (bb->confirmedIntrons) ;
  iMax = arrayMax (aa) ;
  if (iMax)
    {
      ALIGN *bp ;
      int jj ;
      int intronBonus = 0 ;
      int errCost = bb->errCost ;
      
      ap = arrp (aa, 0, ALIGN) ;
      /*   bitSet (bb->isAligned, ap->read) ; */
      for (ii = 0 ; ii < iMax ; ii++, ap++)
	if (read == ap->read)
	  {
	    for (jj = ii + 1, bp = ap + 1 ; jj < iMax && ap->chrom == bp->chrom && bp->read == read && bp->chain == ap->chain && bp->x1 == ap->x2 + 1 ; jj++, bp++)
	      { /* found one intron */

		int chrom = ap->chrom ;
		int a2 = ap->a2 ;
		int x2 = ap->x2 ;
		int b1 = bp->a1 ;
		int y1 = bp->x1 ;
		BOOL ok = TRUE ;
		
		if (b1 < 10 || a2 < 10)
		  continue ;
		if (ap->errors)
		  {
		    int ie, ieMax = arrayMax (ap->errors) ;
		    for (ie = 0 ; ok && ie < ieMax ; ie++)
		      {
			A_ERR *ep = arrp (ap->errors, ie, A_ERR) ;
			if (ep->iShort > x2 - 6 && ep->iShort <= x2 + 6)
			  ok = FALSE ;
		      }
		    if (! ok) continue ;
		  }
		if (bp->errors)
		  {
		    int ie, ieMax = arrayMax (bp->errors) ;
		    for (ie = 0 ; ok && ie < ieMax ; ie++)
		      {
			A_ERR *ep = arrp (bp->errors, ie, A_ERR) ;
			if (ep->iShort >= y1 - 6 && ep->iShort <= y1 + 6)
			  ok = FALSE ;
		      }
		    if (! ok) continue ;
		  }

		
		INTRON *zp = arrayp (bb->confirmedIntrons, arrayMax (bb->confirmedIntrons), INTRON) ;
		Array myDnaG = 0 ;
		
		zp->run = bb->run ;
		zp->chrom = chrom ;
		if (chrom != chromA)
		  {
		    chromA = chrom ;
		    dnaG = arr (pp->bbG.dnas, chromA >> 1, Array) ;
		    dnaGR = arr (pp->bbG.dnasR, chromA >> 1, Array) ;
		    dnaLength = arrayMax (dnaG) ;
		  }

		myDnaG = chrom & 0x1 ? dnaGR : dnaG ;
		zp->a1 = a2 + 1 < arrayMax (myDnaG) ? a2 + 1 : arrayMax (myDnaG) - 1 ;
		zp->a2 = b1 > 0 ? b1 - 1 : 0 ;
		zp->n += (read & 0x1 ? 0 : mult ) ;
		zp->nR += (read & 0x1 ? mult : 0 ) ;
		const char *cp = arrp (myDnaG, zp->a1 - 1, char) ;
		zp->feet[0] = dnaDecodeChar[(int)cp[0]] ;
		zp->feet[1] = dnaDecodeChar[(int)cp[1]] ;
		zp->feet[2] = '_' ;
		cp = arrp (myDnaG, zp->a2 - 2, char) ;
		zp->feet[3] = dnaDecodeChar[(int)cp[0]] ;
		zp->feet[4] = dnaDecodeChar[(int)cp[1]] ;
		zp->feet[5] = 0 ;
		zp->chromLength = dnaLength ;

		if (! strcmp (zp->feet, (read & 0x1) ? "ct_ac" : "gt_ag"))
		  {
		    bb->runStat.gt_ag_Support += mult ;
		    if (bb->isRna >= 0 && bb->runStat.gt_ag_Support > bb->runStat.ct_ac_Support)
		      intronBonus++ ;
		  }
		if (! strcmp (zp->feet, (read & 0x1) ? "gt_ag" : "ct_ac"))
		  {
		    bb->runStat.ct_ac_Support += mult ;
		    if (bb->isRna >= 0 && bb->runStat.gt_ag_Support < bb->runStat.ct_ac_Support)
		      intronBonus++ ;
		  }
		if (bb->isRna < 0)
		  intronBonus++ ; /* all discontinuities lower the global score */
	      }
	  }
      intronBonus *= 2 * errCost * (bb->isRna >= 0 ? 1 : -1) ;
      
      ap = arrp (aa, 0, ALIGN) ;
      if (intronBonus)
	for (ii = 0 ; ii < iMax ; ii++, ap++)
	  if (read == ap->read)
	    {
	      /* ap->score += intronBonus ; */
	      ap->chainScore += intronBonus ;
	    }
    }
  /* register the double introns */
  int intronMax = arrayMax (bb->confirmedIntrons) ;
  if (pp->introns)
    {
      
      for (ii = intronMaxOld ; ii < intronMax -1 ; ii++)
	{
	  INTRON *zp1 = arrayp (bb->confirmedIntrons, ii, INTRON) ;
	  INTRON *zp2 = arrayp (bb->confirmedIntrons, ii + 1, INTRON) ;
	  
	  if (
	      (
	       ((zp1->chrom & 0x1) == 0) &&
	       zp1->chrom == zp2->chrom && zp1->n == zp2->n &&
	       (zp1->a1 < zp1->a2 && zp1->a2 < zp2->a1 && zp2->a1 < zp2->a2)  &&
	       (
		(! strcmp (zp1->feet, "gt_ag") && ! strcmp (zp2->feet, "gt_ag")) ||
		(! strcmp (zp1->feet, "gc_ag") && ! strcmp (zp2->feet, "gt_ag")) ||
		(! strcmp (zp1->feet, "gt_ag") && ! strcmp (zp2->feet, "gc_ag"))  ||
		(! strcmp (zp1->feet, "ct_ac") && ! strcmp (zp2->feet, "ct_ac")) ||
		(! strcmp (zp1->feet, "ct_gc") && ! strcmp (zp2->feet, "ct_ac")) ||
		(! strcmp (zp1->feet, "ct_ac") && ! strcmp (zp2->feet, "ct_gc"))  
		)
	       )
	      ||
	      (
	       (zp1->chrom & 0x1) &&
	       zp1->chrom == zp2->chrom && zp1->n == zp2->n &&
	       (zp1->a1 < zp1->a2 && zp2->a2 > zp1->a1 && zp2->a1 < zp2->a2)  &&
	       (
		(! strcmp (zp1->feet, "gt_ag") && ! strcmp (zp2->feet, "gt_ag")) ||
		(! strcmp (zp1->feet, "gc_ag") && ! strcmp (zp2->feet, "gt_ag")) ||
		(! strcmp (zp1->feet, "gt_ag") && ! strcmp (zp2->feet, "gc_ag"))  ||
		(! strcmp (zp1->feet, "ct_ac") && ! strcmp (zp2->feet, "ct_ac")) ||
		(! strcmp (zp1->feet, "ct_gc") && ! strcmp (zp2->feet, "ct_ac")) ||
		(! strcmp (zp1->feet, "ct_ac") && ! strcmp (zp2->feet, "ct_gc"))  
		)
	       )
	      ) /* same chain chain  good topology*/
	    {
	      DOUBLEINTRON *zzp = arrayp (bb->doubleIntrons, arrayMax (bb->doubleIntrons), DOUBLEINTRON) ;
	      zzp->chromLength = zp1->chromLength ;
	      zzp->run = bb->run ;

	      if (zp1->chrom != chromA)
		{
		  chromA = zp1->chrom ;
		  dnaG = arr (pp->bbG.dnas, chromA >> 1, Array) ;
		  dnaGR = arr (pp->bbG.dnasR, chromA >> 1, Array) ;
		  dnaLength = arrayMax (dnaG) ;
		}

	      if (zp1->chrom & 0x1)
		{
		  zzp->nR = mult ;
		  zzp->chrom = zp1->chrom & (~0x1) ;
		  zzp->a1 = dnaLength - zp2->a2 + 1 ; zzp->a2 = dnaLength - zp2->a1 + 1 ;
		  zzp->b1 = dnaLength - zp1->a2 + 1 ; zzp->b2 = dnaLength - zp1->a1 + 1 ;
		  memcpy (zzp->feet1, zp2->feet, 6) ; flipFeet (zzp->feet1) ;
		  memcpy (zzp->feet2, zp1->feet, 6) ; flipFeet (zzp->feet2) ;
		}
	      else
		{
		  zzp->n = mult ;
		  zzp->chrom = zp1->chrom ;
		  zzp->a1 = zp1->a1 ; zzp->a2 = zp1->a2 ;
		  zzp->b1 = zp2->a1 ; zzp->b2 = zp2->a2 ;
		  memcpy (zzp->feet1, zp1->feet, 6) ;
		  memcpy (zzp->feet2, zp2->feet, 6) ;
		}
	    }
	}
      

      intronMax = arrayMax (bb->confirmedIntrons) ;
      for (ii = intronMaxOld ; ii < intronMax ; ii++)
	{
	  /* flip and reset the count which was overloaded with chain */
	  INTRON *zp = arrayp (bb->confirmedIntrons, ii, INTRON) ;
	  
	  if (read & 0x1)   { zp->n = 0 ; zp->nR = mult ; }
	  else { zp->n = mult ; zp->nR = 0 ; } 

	  if (zp->chrom & 0x1)
	    {
	      int chromLength = zp->chromLength ;
	      int a1 = zp->a1 ;

	      zp->chrom ^= 0x1 ;
	      zp->a1 = chromLength - zp->a2 + 1 ;
	      zp->a2 = chromLength - a1 + 1 ;
	      flipFeet (zp->feet) ;

	      int n = zp->n ; zp->n = zp->nR ; zp->nR = n ;
	    }
	}
    }
  
  /* format the errors, must come after register introns since here we destroy the errors */
  iMax = arrayMax (aa) ;
  if (iMax)
    for (ii = 0, ap = arrp (aa, ii, ALIGN) ; ii < iMax ; ii++, ap++)
      if (read == ap->read)
	{
	  if (nChains == 1 && ap->chain == 1 && ap->x1 == ap->chainX1 && ap->x1 > ap->leftClip + 15)
	    bb->runStat.nPartialReads += mult ;
	  if (nChains == 1 && ap->chain == 1 && ap->x2 == ap->chainX2 && ap->x2 < ap->rightClip - 15)
	    bb->runStat.nPartialReads += mult ;
	  if (ap->chrom != chromA)
	    {
	      chromA = ap->chrom ;
	      dnaG = arr (pp->bbG.dnas, chromA >> 1, Array) ;
	      dnaGR = arr (pp->bbG.dnasR, chromA >> 1, Array) ;
	      dnaLength = arrayMax (dnaG) ;
	    }
	  if (0 && ap->nErr) fprintf (stderr, "read=%d nErr=%d lane=%d r=%s\n", read, ap->nErr, bb->lane, dictName(bb->dict, read >> 1)) ;
	  if (ap->nErr &&   /* we have cases where ap->errors != 0 yet ap->errors has beed arrayDestroyed , i do not know why */
	      ap->errors && 
	      arrayExists (ap->errors))
	    {
	      unsigned int flip = 0 ;
	      
	      dna = ap->read & 0x1 ? dna2 : dna1 ;
	      
	      if (bb->runStat.p.nPairs && (ap->read & 0x1))
		flip = 0x0f ; /* will flip last 4 bits */
	      if (arrayMax (ap->errors))
		mergeErrors (bb->errors, ap->errors, flip) ;
	      if (arrayMax (ap->errors))
		alignFormatErrors (pp, bb, ap, dna, dnaG, dnaGR, read, mult) ;	  
	      if (0 && ! pp->sam && ! pp->bam)
		{ arrayDestroy (ap->errors) ; ap->errors = 0 ; }
	    }
	  if (ap->chrom & 0x1)
	    {
	      ap->a1 = dnaLength - ap->a1 + 1 ;
	      ap->a2 = dnaLength - ap->a2 + 1 ;
	      ap->chainA1 = dnaLength - ap->chainA1 + 1 ;
	      ap->chainA2 = dnaLength - ap->chainA2 + 1 ;
	    }
	  else
	    {
	      int dummy = ap->mateA1 ;
	      ap->mateA1 = dnaLength - ap->mateA2 + 1 ;
	      ap->mateA2 = dnaLength - dummy  + 1 ;
	    }
	}

  /* register the alignments */
  long int kMax = bigArrayMax (aaa) ;
  iMax = arrayMax (aa) ;
  if (iMax)
    {
      ap = arrp (aa, 0, ALIGN) ;
      /*   bitSet (bb->isAligned, ap->read) ; */
      for (ii = 0 ; ii < iMax ; ii++, ap++)
	if (read == ap->read)
	  {
	    vp = bigArrayp (aaa, kMax++, ALIGN) ;
	    *vp = *ap ;
	    if (ap->a1 < 0) messcrash ("bad value in alignDoRegisterOnePair") ;
	    if (ap->a2 < 0) messcrash ("bad value in alignDoRegisterOnePair") ;
	    vp->nChains = nChains ;
	    vp->nTargetRepeats = nChains ;
	  }
    }

  return ;
} /* alignDoRegisterOnePair */

/**************************************************************/
static void alignDoOneRead (const PP *pp, BB *bb
			    , Array aaa, BigArray hits
			    , Array aa, Array err, Array bestAp
			    , int maxJump, int maxJump2)
{   
  BOOL debug = FALSE ;
  AC_HANDLE h = ac_new_handle () ;
  HIT * restrict hit ;
  ALIGN *ap = 0 ;
  long int ii, iMax = bigArrayMax (hits), kMax = 0 ;
  int a1, a2, x1, x2 ;
  int b1 = 0, b2 = 0, y1 = 0, y2 = 0, ha1 = 0, readOld = 0, chromOld = 0, readA = 0, chromA = 0, read1 = 0, iiGood = 0 ;
  Array dna = 0, dnaG = 0, dnaGR = 0 ;
  Array dnaG1 = 0, dnaGR1 = 0 ;
  Array introns = arrayHandleCreate (32, ALIGN, bb->h) ;
  int errMax = pp->errMax ; /* 999999 ; */
  int chromLength = 0 ;
  /*
    HIT * restrict h1 ;
    int r1 = 0, nh1 = 0, chrom1 = 0 ;
  */
  int errCost = bb->errCost ;
  /*   unsigned int uu = 0 ; */
  int donor = 0, acceptor = 0 ;
  int targetClass = 0 ;
  int intronBonus  = 1 ; /* this is a coodinate bonus, not a score bonus */
  /*
    BOOL ignoreIntronSeeds = FALSE ;
    * code stall on some RefSeqT2T XR with very highly repeated intron seeds
    * XM_047446984.1|Gene|LOC124908110|GeneId|124908110 has 20k and 120k hits
    */
  int nTargetRepeats  = 1 ;
  int nTargetRepeatsOld = 0 ;
  const int nTRmask = (0x1 << NTARGETREPEATBITS) - 1 ;

  y1 = y2 = 0 ;
  for (ii = 0, hit = bigArrp (hits, 0, HIT) ; ii < iMax ; ii++, hit++)
    {
      int read = hit->read ;
      int chrom = ((hit->chrom >> 2)<<1) | (hit->chrom & 0x1)  ;
      BOOL isDown = TRUE ;
      BOOL isDown2 = TRUE ;
      BOOL isIntron = ((hit->x1  >> NTARGETREPEATBITS )  & 0x7) ? TRUE : FALSE ;
      if (! read || ! chrom)
	continue ;
      if (ii < iMax -1 && ! memcmp (hit, hit + 1, sizeof (HIT)))
	continue ;
      if (read != read1)
	{
	  kMax = arrayMax (aa) ;
	  read1 = read ;
	  if (kMax)
	    { /* create chain scores */
	      if (kMax > 1) arraySort (aa, saAlignOrder) ;
	      int nMask = findIntronMates (pp, bb, aa, bb->intronHits) ;
	      alignSelectBestDynamicPath (pp, bb, aaa, aa, dna, chromA, dnaG, dnaGR, bestAp, maxJump, maxJump2, nMask) ;
	    }
	  arrayMax (aa) = kMax = 0 ;
	  arrayMax (introns) = 0 ;
	}

      if (read != readA)
	{ readA = read ; dna = arr (bb->dnas, read, Array) ; }
      /*      ignoreIntronSeeds = (iMax > arrayMax (dna) ? TRUE : FALSE) ; */
      if (chrom != chromA)
	{
	  chromA = chrom ;
	  dnaG = arr (pp->bbG.dnas, chrom >> 1, Array) ;
	  dnaGR = arr (pp->bbG.dnasR, chrom >> 1, Array) ;
	  chromLength = arrayMax (dnaG) ;
	  targetClass = pp->targetClasses[chrom >> 1] ; /* then carried in the ALIGN */
	}

      x1 = hit->x1 ;
      nTargetRepeats = (x1 & nTRmask) ;
      if (arrayMax (dna) > 200 &&  nTargetRepeats > 20)
	continue ;
      x1 = x1 >> NTARGETREPEATBITS ;
      /* if (0 && x1 && ignoreIntronSeeds) continue ; */
      BOOL isIntronDown = (x1 >> 2) & 0x1 ;
      isDown = isDown2 = (chrom & 0x1)  ? FALSE : TRUE ;
      donor = x1 & 0x1 ;
      acceptor = x1 & 0x2 ;
      int DA = x1 & 0x3 ;
      x1 = x1 >> 3 ; x2 = x1 + 1 ;    /* bio coordinates */   
      if (isDown)   /* plus strand of the genome */
	{
	  a1 =
	    hit->a1
	    + x1
	    + (isIntron ? intronBonus : 0) 
	    - 1 ;        /* compensate avoid zero */
	  a2 = a1 + 1 ;
	  if (donor) donor = a1 + 2 ; /* first base of intron */
	  if (acceptor) acceptor = a1 - 1 ; /* last base of intron */
	  dnaG1 = dnaG ; dnaGR1 = dnaGR ;
	}
      else   /* minus strand of the genome */
	{
	  a1 =
	    hit->a1
	    - x1
	    + (isIntron ? intronBonus : 0) 
	    - 1 ;        /* compensate avoid zero */
	  a2 = a1 - 1 ;
	  if (donor) donor = a1 - 2 ; /* first base of intron */
	  if (acceptor) acceptor = a1 + 1 ; /* last base of intron */
	  /* int a0 = a1 ; a1 = a2 ; a2 = a0 ; */
	  a1 = chromLength - a1 + 1 ;
	  a2 = chromLength - a2 + 1 ;
	  isDown = TRUE ;
	  dnaG1 = dnaGR ; dnaGR1 = dnaG ;
	}
      if (! isDown) messcrash ("idown =0") ;
      if (! isIntronDown)
	{ donor = - donor ; acceptor = - acceptor ; }
      if (1 && read == readOld && chrom == chromOld && 
	  x1 >= y1 && x2 <= y2 && hit->a1 < ha1 + 3 &&   
	  a1 >= b1 && a2 <= b2 &&
	  nTargetRepeats >= (nTargetRepeatsOld >> 1)
	  )
	{
	  if (debug) fprintf (stderr, "Hit %ld\tr=%d\t%d\t%d\tc=%d\t%d\t%d\tDoublet of %d\t%s\t%d\n", ii, read, x1, x2, chrom, a1, a2, iiGood, dictName (pp->bbG.dict, chrom >> 1), hit->a1) ;
	  hit->read = 0 ;  /* remove doublets */
	  if (kMax && ap)
	    {
	      if (donor)
		ap->donor = donor ;  /* uninitialized ? */
	      if (acceptor)
		ap->acceptor = acceptor ;
	    }
	}
      else 
	{
	  chromOld = 0 ;
	  int a0 = a1, x0 = x1 ;
	  /* The seeds are exact, 9 bases on the short targets, 16 to 19 otherwise, so we do not impose a longer exon here,
	   * a limit of 22 would lose most exons shorter than 22 bases.
	   * The limits on the whole chain are applied in alignSelectBestDynamicPath
	   */
	  int myMinAli = SHORTSEEDLENGTH ;
	  if (debug) fprintf (stderr, "Hit %ld\tr=%d\t%d\t%d\tc=%d\t%d\t%d\tbefore align\t%s\t%u lane=%d r=%s\n"
				   , ii, read, x1, x2, chrom, a1, a2, dictName (pp->bbG.dict, chrom >> 1), hit->a1, bb->lane, dictName (bb->dict, read >> 1))  ;
	  if (alignExtendHit (dna, dnaG1, dnaGR1, err, TRUE, chromLength, &a1, &a2, &x1, &x2, errCost, DA, errMax, myMinAli, maxJump))
	    {
	      if (debug) fprintf (stderr, "Hit %ld\tr=%d\t%d\t%d\tc=%d\t%d\t%d\tAccepted\t%s, u=%u, nErr=%d, DA=%d\n"
				  , ii, read, x1, x2, chrom, a1, a2
				  , dictName (pp->bbG.dict, chrom >> 1)
				  , hit->a1
				  , arrayMax (err)
				  , DA
				  ) ;
	      ap = arrayp (aa, kMax++, ALIGN) ;
	      memset (ap, 0, sizeof (ALIGN)) ;
	      ap->read = read ;
	      ap->chrom = chrom ;
	      ap->targetClass = targetClass ;
	      ap->a0 = a0 ;
	      ap->a1 = a1 ;
	      ap->a2 = a2 ;
	      ap->x0 = x0 ;
	      ap->x1 = x1 ;
	      ap->x2 = x2 ;
	      ap->nTargetRepeats = nTargetRepeats ;
	      ap->donor = donor ;
	      ap->acceptor = acceptor ;
	      ap->readLength = arrayMax (dna) ;
	      ap->nErr = arrayMax (err) ;
	      if (ap->nErr)
		ap->errors = arrayHandleCopy (err, bb->h) ;
	      readOld = read ;
	      chromOld = chrom ;
	      nTargetRepeatsOld = nTargetRepeats ;
	      b1 = a1 ; b2 = a2 ; y1 = x1 ; y2 = x2 ; ha1 = hit->a1 ; iiGood = ii ;
	    }
	  else
	    {
	      if (debug) fprintf (stderr, "Hit %ld\tr=%d\t%d\t%d\tc=%d\t%d\t%d\tRejected\tu=%d\n", ii, read, x1, x2, chrom, a1, a2, hit->a1) ;
	      hit->read = 0 ; /* remove false positive */
	    }
	}
    }

  kMax = arrayMax (aa) ;
  if (kMax)
    { /* create chain scores */
      if (kMax > 1) arraySort (aa, saAlignOrder) ;
      int nMask = findIntronMates (pp, bb, aa, bb->intronHits) ;
      alignSelectBestDynamicPath (pp, bb, aaa, aa, dna, chromA, dnaG, dnaGR, bestAp, maxJump, maxJump2, nMask) ;
    }

  ac_free (h) ;
  return ;
} /* alignDoOneRead */

/**************************************************************/
/**************************************************************/
typedef struct pairStruct { int j1, j2, score, chrom, a1, a2, da, db ; } PAIR ;
static int pairOrder (const void *va, const void *vb)
{
  const PAIR *up = va ;
  const PAIR *vp = vb ;
  int n ;
  n = up->score - vp->score ; if (n) return -n ;
  n = up->j1 - vp->j1 ; if (n) return n ;
  n = up->db - vp->db ; if (n) return n ;
  n = up->j2 - vp->j2 ; if (n) return n ;
  n = up->chrom - vp->chrom ; if (n) return n ;
  n = up->a1 - vp->a1 ; if (n) return n ;
  n = up->a2 - vp->a2 ; if (n) return n ;

  return 0 ;
} /* pairOrder */

static int pairOrder2 (const void *va, const void *vb)
{
  const PAIR *up = va ;
  const PAIR *vp = vb ;
  int n ;
  n = up->db - vp->db ; if (n) return n ;
  
  return 0 ;
} /* pairOrder */

/**************************************************************/

static void showPairs (Array pairs)
{
  int ii, iMax = pairs ? arrayMax (pairs) : 0 ;
  PAIR *p = iMax ? arrp (pairs, 0, PAIR) : 0 ;
  
  for (ii = 0 ; ii < iMax ; ii++, p++)
    {
      printf ("%d\tchrom%d\ts=%d\t%d\t%d\tda=%d\tdb=%d\ta1=%d\ta2=%d\n"
	       , ii, p->chrom, p->score
	      , p->j1, p->j2
	      , p->da, p->db, p->a1, p->a2
	      ) ;
      
    } /* showPairs */
} /* showPairs */

/**************************************************************/
static void alignDoOnePair (const PP *pp, BB *bb
			    , BigArray aaaa, BigArray hits
			    , Array aa, Array err, ADAPTORS *adaptors)
{
  AC_HANDLE h = ac_new_handle () ;
  HIT *hit ;
  long int ii, iMax = arrayMax (hits) ;
  int read1, read2 ;
  Array aaa = arrayHandleCreate (128, ALIGN, h) ;
  Array bestAp1 = arrayHandleCreate (8, int, h) ;
  Array bestAp2 = 0 ;
  int maxJump = MAXJUMP ;
  int maxJump2 = MAXJUMP2 ;

  /* maxJump = maxJump2 = 1 ; */ 
  read1 = bigArr (hits, 0, HIT).read ;
  read2 = bigArr (hits, iMax -1, HIT).read ;

  if (read1 != read2)
    {
      int iMax1 ;
      for (ii = 0, hit = bigArrp (hits, 0, HIT) ; ii < iMax ; hit++, ii++)
	if (hit->read == read2)
	  break ;
      arrayMax (hits)  = iMax1 = ii ;
      alignDoOneRead (pp, bb, aaa, hits, aa, err, bestAp1, maxJump, maxJump2) ;
      arrayMax (hits) = iMax ;
      if (iMax > iMax1)
	for (ii = iMax1, hit = bigArrp (hits, ii, HIT) ; ii < iMax ; hit++, ii++)
	  *(hit - iMax1) = *hit ;
      arrayMax (hits) = iMax - iMax1 ;
      arrayMax (aa) = arrayMax (err) = 0 ;
      bestAp2 = arrayHandleCreate (8, int, h) ;
      iMax1 = arrayMax (aaa) ;
      alignDoOneRead (pp, bb, aaa, hits, aa, err, bestAp2, maxJump, maxJump2) ;
    }
  else
    alignDoOneRead (pp, bb, aaa, hits, aa, err, bestAp1, maxJump, maxJump2) ;

  iMax = arrayMax (aaa) ;
  array (aaa, iMax, ALIGN).read = 0 ; /* impose a zero terminal record */
  arrayMax (aaa) = iMax ;
  int chromA = 0 ;
  int dnaLength = 0 ;
  if (bestAp2) /* we have a pair, good  example polyA_B_1 read 144/145*/
    {
      alignLocateChains (bestAp1, aaa, read1, FALSE) ;
      alignLocateChains (bestAp2, aaa, read2, FALSE) ;
      
      int iMax1 = arrayMax (bestAp1) ;
      int iMax2 = arrayMax (bestAp2) ;
      
      if (iMax1 && iMax2)
	{
	  Array pairs = arrayHandleCreate (iMax1 * iMax2 , PAIR, h) ;
	  PAIR *px ;
	  int i1, i2 ;
	  int jj = 0 ;
	  ALIGN *up, *vp ;
	  int bestDb = 99999999 ;
	  int bestScore = 0 ;
	  BOOL isCompatiblePair = FALSE ;
	  BOOL isCirclePair = FALSE ;
	  
	  for (i1 = 1 ; i1 < iMax1 ; i1++)
	    {
	      int j1 = arr (bestAp1, i1, int) ;
	      if (!j1) continue ;
	      up = arrp (aaa, j1 - 1, ALIGN) ;

	      for (i2 = 1 ; i2 < iMax2 ; i2++)
		{
		  int j2 = arr (bestAp2, i2, int) ;
		  if (!j2) continue ;
		  vp = arrp (aaa, j2 - 1, ALIGN) ;
		  if ((up->chrom ^ vp->chrom) == 0x1)
		    {
		      BOOL isDown = vp->chrom & 0x1 ;
		      ALIGN *uq, *vq ;
		      if ((up->chrom >> 1) != chromA)
			{
			  chromA = up->chrom >> 1 ;
			  Array dna = arr (pp->bbG.dnas, chromA, Array) ;
			  dnaLength = dna ? arrayMax (dna) : 0 ;
			}
		      
		      /* switch to positive strand coordinates with uq in positive orientation --->   and vq in negative orientation <---- */
		      if (isDown)
			{ uq = up ; vq = vp ; }
		      else
			{ uq = vp ; vq = up ; } 
		      int uA1 = uq->chainA1 ;
		      int vA1 = dnaLength - vq->chainA1 + 1 ;
		      int uA2 = uq->chainA2 ;
		      int vA2 = dnaLength - vq->chainA2  +  1;

		      int da = vA1 - uA1 ;
		      int db = vA2 - uA2 ;
		      int score = up->chainScore + vp->chainScore ;
		      if (da > -10000 && db < 1000000 && db <= bestDb && score >= bestScore) /* true pair */
			{
			  if (da < 0)
			    {  isCirclePair = TRUE ;  continue ; }

			  bestDb = db ;
			  if (score > bestScore) bestScore = score ;
			  px = arrayp (pairs, jj++, PAIR) ;
			  px->j1 = isDown ? j1 - 1 : j2 - 1 ;
			  px->j2 = isDown ? j2 - 1 : j1 - 1 ;
			  px->chrom = chromA ;
			  px->a1 = uA1 ;
			  px->a2 = vA2 ;
			  px->da = da ;
			  px->db = db ;
			  px->score = score ;
			}
		    }
		}
	    }
	  int jMax = jj ;
	  if (jMax)
	    {
	      int j1 ;
	      PAIR *px0 = arrayp (pairs, 0, PAIR)  ;
	      int kk = 0 ;
	      int bestScore, bestDb ;
	      Array aaa1 = arrayHandleCreate (arrayMax (aaa), ALIGN, h) ;
	      
	      /* keep best scores */
	      arraySort (pairs, pairOrder) ;
	      px0 = arrayp (pairs, 0, PAIR)  ;
	      for (j1 = 0, bestScore = px0->score ; j1 < jMax ; j1++)
		if (px0[j1].score < bestScore)
		  break ;
	      jMax = arrayMax (pairs) = j1 ;

	      /* keep closest pairs */
	      arraySort (pairs, pairOrder2) ;
	      px0 = arrayp (pairs, 0, PAIR)  ;
	      for (j1 = 0, bestDb = px0->db ; j1 < jMax ; j1++)
		if (px0[j1].db > 200 && px0[j1].db > 2 * bestDb)  /* negative bestDb (overlapping reads) must not reject itself  */
		  break ;
	      jMax = arrayMax (pairs) = j1 ;

	      for (j1 = 0, px = px0 ; j1 < jMax ; j1++, px++)
		{
		  ALIGN *up1, *vp1 ;
		  int score = px->score ;
		  up = arrp (aaa, px->j1, ALIGN) ;
		  vp = arrp (aaa, px->j2, ALIGN) ;
		  
		  for (up1 = up ; up1->chain == up->chain && up1->read == up->read ; up1++)
		    {
		      up1->pairScore = score ;
		      up1->mateChrom = j1 + 1 ;     /* temporary */
		      up1->mateA1 = vp->chainA1 ;
		      up1->mateA2 = vp->chainA2 ;
		    }
		  for (vp1 = vp ; vp1->chain == vp->chain && vp1->read == vp->read ; vp1++)
		    {
		      vp1->pairScore = score ;
		      vp1->mateChrom = j1 + 1 ;     /* temporary */
		      vp1->mateA1 = up->chainA1 ;
		      vp1->mateA2 = up->chainA2 ;
		    }
		}

	      jMax = arrayMax (aaa) ;
	      for (j1 = kk = 0, up = arrp (aaa, 0, ALIGN) ; j1 < jMax ; j1++, up++)
		{
		  if (up->pairScore)
		    {
		      up->chain = up->mateChrom ;
		      up->mateChrom = up->chrom ^ 0x1 ;
		      
		      ALIGN *zp = arrayp (aaa1, kk++, ALIGN) ;
		      *zp = *up ;
		    }
		}
		  
	      if (kk)
		{
		  isCompatiblePair = TRUE ;
		  ALIGN *zp = arrayp (aaa, kk, ALIGN) ; memset (zp, 0, sizeof (ALIGN)) ;
		  memcpy (arrp (aaa, 0, ALIGN), arrp (aaa1, 0, ALIGN), kk * sizeof (ALIGN)) ;
		}
	      arrayMax (aaa) = kk ;
	    }
	  bb->runStat.nPairsAligned++ ;
	  if (isCompatiblePair)
	    bb->runStat.nCompatiblePairs++ ;
	  else
	    {
	      bb->runStat.nIncompatiblePairs++  ;
	      
	      if (isCirclePair) /* isCirclePair */
		bb->runStat.nCirclePairs++ ;
	    }
	}
    }


  /* register the best pairs */
  iMax = arrayMax (aaa) ;
  if (iMax)
    {
      arraySort (aaa, saAlignOrder) ;
      arrayCompress (aaa) ;

      alignLocateChains (bestAp1, aaa, read1, FALSE) ;
      if (bestAp2) alignLocateChains (bestAp2, aaa, read2, FALSE) ;
      

      alignDoRegisterOnePair (pp, bb, aaaa, aaa, read1, bestAp1, adaptors) ;
      if (bestAp2) alignDoRegisterOnePair (pp, bb, aaaa, aaa, read2, bestAp2, adaptors) ;
    }
  ac_free (h) ;
} /* alignDoOnePair */

/**************************************************************/

void saAlignDo (const PP *pp, BB *bb)
{
  AC_HANDLE h = 0 ;
  BOOL redo = FALSE ;
  int pass = 0 ;
  HIT * restrict hit ;
  HIT *h1, *h2 ;
  long int iii, iiiMax, diii, ii, jj, iMax ;
  BigArray hits = 0 ;
  BigArray hits2 = 0 ;
  Array aa = 0 ;
  Array err = 0 ;
  BigArray aaa = 0 ;
  Array countChroms = 0 ;
  int n = NTARGETREPEATBITS ;
  int mask = (1 << n) - 1 ;
  ADAPTORS adaptors = {{0}} ;
  BOOL SMS = bb->sms ? TRUE : FALSE ;
  
  RUNPAR rp ;       /* parameters used in the current pass */
  RunSTAT *s0 = 0 ; /* to restart from these numbers if the pilot block must be aligned again */

  saRunParWait (bb, &rp) ; /* the pilot block proceeds, all other blocks wait */
  if (rp.minAli[0] <= 0)
    rp.minAli[0] = pp->seedLength ;
  adaptors = rp.adaptors ;
  const ADAPTORS codingAdaptors = rp.adaptors ; /* already clipped in this block, see saCodeSequenceSeeds */
  bb->isRna = rp.isRna ;   /* in pilot block, defaults to 0=RNA */
  bb->isWorm = rp.isWorm ;
  bb->errCost = rp.errCost ;
  bb->runStat.p.minAli = rp.minAli[0] ;
  bb->shortMode = rp.shortMode ;
  for (int i = 0 ; i < 2 ; i++)
    bb->minScore[i] = rp.minScore[i] ;
  if (bb->isPilot)
    {
      s0 = (RunSTAT *) halloc (sizeof (RunSTAT), bb->h) ;
      *s0 = bb->runStat ;
    }

  if (bb->intronHits && bigArrayMax (bb->intronHits) > 1)
    {
      bigArraySort (bb->intronHits, intronHitOrder) ; /* hitReadOrder */
      bigArrayCompress (bb->intronHits) ;
    }
  
 secondPass:
  h = ac_new_handle () ;
  hits = bigArrayHandleCreate (256, HIT, h) ;
  hits2 = bigArrayHandleCreate (256, HIT, h) ;  
  aa = arrayHandleCreate (128, ALIGN, h) ;
  err = arrayHandleCreate (256, A_ERR, h) ;
  aaa = bigArrayHandleCreate (1 << 15, ALIGN, h) ;
  countChroms = arrayHandleCreate (256, COUNTCHROM, h) ;
  bb->confirmedSLs = arrayHandleCreate (6400, SLS, bb->h) ;
  bb->confirmedPolyAs = arrayHandleCreate (64000, POLYA, bb->h) ;
  bb->confirmedIntrons = arrayHandleCreate (64000, INTRON, bb->h) ;
  bb->doubleIntrons = arrayHandleCreate (64000, DOUBLEINTRON, bb->h) ;
  bb->runStat.alignedLengthDistribution = arrayHandleCreate (bb->runStat.p.maxReadLength, long int, bb->h) ;
  /*
    bb->isAligned = bitSetHandleCreate (bb->nSeqs, bb->h) ;
  */

  iiiMax = SMS ? (bb->sms ? bigArrayMax (bb->sms) : 0) : (bb->hits ? bigArrayMax (bb->hits) : 0) ;

  for (iii = 0 ; iii < iiiMax ; iii++)
    {
      int nn =  1 ;
      if (SMS)
	{
	  if (!bb->hits)
	    {
	      bb->hits =  bigArrayHandleCreate(256, HIT, bb->h);
	      bb->intronHits = bigArrayHandleCreate (128, INTRONHIT, bb->h) ;
	    }
	  diii = saGetPairHits (pp, bb, iii) ;
	  nn = iMax = bigArrayMax (bb->hits) ;
	  hit = iMax ? bigArrp (bb->hits, 0, HIT) : 0 ;
	  ii = 0 ;
	  if (bb->intronHits && bigArrayMax (bb->intronHits) > 1)
	    {
	      bigArraySort (bb->intronHits, intronHitOrder) ; /* hitReadOrder */
	      bigArrayCompress (bb->intronHits) ;
	    }
	}
      else
	{
	  hit = bigArrp (bb->hits, iii, HIT) ;
	  iMax = iiiMax ;
	  ii = iii ;

	  
	  unsigned int read = hit->read, pair = read >> 1 ;
	  for (jj = ii + 1, h1 = hit + 1 ; jj < iMax && (h1->read >> 1) == pair ; jj++, h1++)
	    nn++ ;
	  diii = nn ;
	}
      hits = bb->hits ;

      if (nn)
	{
	  HIT *up = bigArrayp (hits, 0, HIT) ;
	  int read = up->read >> 1 ;
	  if (! read || read > dictMax (bb->dict))
	    nn = 0 ;
	}
      if (nn >= 1) /* this read has n+1 hit */
	{ /* create  a copy of the hits of that read */
	  h2 = bigArrayp (hits, nn - 1, HIT) ; /* make room */
	  bigArrayMax (hits) = nn ;
	  h2 = bigArrayp (hits, 0, HIT) ; /* make room */
	  memcpy (h2, hit, nn * sizeof(HIT)) ;

	  /* bb->hits, hence its slice hits, are in hitPairOrder : pair, chrom, position */

	  if (1)
	    {
	      int chrom = 0, mult ;
	      int k, kk = 0, a1 = 0 ;
	      HIT *up  ;
	      COUNTCHROM *zp = 0, *zp0 = 0 ;
	      arrayMax (countChroms) = 0 ;

	      /* establish zones */
	      for (k = kk = 0, up = bigArrayp (hits, 0, HIT) ; k < nn ; up++, k++)
		{
		  BOOL isIntron = ((up->x1  >> NTARGETREPEATBITS )  & 0x7) ? TRUE : FALSE ;
		  if (bb->isRna < 0 && isIntron) continue ;
		  /* up->a1 is unsigned, but it is negative if the read starts before the first base of the target */
		  int da = (int) (up->a1 - (unsigned int) a1) ;
		  if (up->chrom != chrom || da > 1000000 || da < -1000000)
		    {
		      a1 = up->a1 ;

		      zp = arrayp (countChroms, kk++, COUNTCHROM) ;
		      zp->i1 = zp->i2 = k ;
		      zp->a1 = zp->a2 = up->a1 + (up->x1 >> NSHIFTEDTARGETREPEATBITS) ;
		      zp->chrom = chrom = up->chrom ;
		    }
		  else
		    {  /* hits to this chrom are between [zp->a1,zp->a2] */
		      zp->i2 = k ;
		      zp->a2 = up->a1 + (up->x1 >> NSHIFTEDTARGETREPEATBITS) ;
		      a1 = up->a1 ;
		    }
		}

	      /* compute scores as number of seeds in the read x coordinates */
	      if (kk > 0)
		{
		  for (k = 0, zp = arrayp (countChroms, 0, COUNTCHROM)  ; k < kk ; k++, zp++)
		    {
		      int ii, i1 = zp->i1, i2 = zp->i2 + 1 ;
		      int x0 = -999999999 ;

		      zp->seeds = 0 ;
		      zp->seed1 = 0 ;
		      zp->seed2 = 0 ;
		      zp->seed4 = 0 ;
		      zp->seed8 = 0 ;
		      zp->seed16 = 0 ;
		      zp->seed32 = 0 ;
		      zp->weight = 0 ;
		      
		      bigArraySortSlice (hits, i1, i2, hitReadPosOrder) ;
		      for (ii = i1, up = bigArrp (hits, ii, HIT) ; ii < i2 ; ii++, up++)
			{
			  int x1 = up->x1 >> NSHIFTEDTARGETREPEATBITS ;
			  if (x1 > x0)
			    {
			      x0 = x1 ;
			      mult = up->x1 & mask ;
			      /* zp->weight += mult < 4 ? 720/mult : 720/(4 * mult * mult) ; */
			      if (!zp->seeds) zp->x1 = zp->x2 = x1 ;
			      else zp->x2 = x1 ;
			      zp->seeds++ ;
			      if (mult == 1)       { zp->seed1++ ;  zp->weight += 4 ; }
			      else if (mult == 2)  { zp->seed2++ ;  zp->weight += 3 ; }
			      else if (mult <= 4)  { zp->seed4++ ;  zp->weight += 2 ; }
			      else if (mult <= 8)  { zp->seed8++ ;  zp->weight += 1 ; }
			      else if (mult <= 16) { zp->seed16++ ; zp->weight += 1 ; }
			      else if (mult <= 32) { zp->seed32++ ; zp->weight += 1 ; }
			      if (0) zp->weight = zp->seeds ;
			    }
			}
		    }
		  arraySort (countChroms, countChromOrder) ;
		  /* copy the relevant hits */
		  bigArrayMax (hits2) = 0 ;

		  int mm = 0, k8 = 1 ;
		  zp = zp0 = arrayp (countChroms, 0, COUNTCHROM) ;
		  if (zp->seed1 < zp->seed2) k8 = 2 ;
		  if (zp->seed1 < zp->seed4) k8 = 4 ;
		  if (zp->seed1 < zp->seed8) k8 = 8 ;
		  if (zp->seed1 < zp->seed16) k8 = 8 ;
		  if (zp->seed1 < zp->seed32) k8 = 8 ;
		  if (0 && zp->seed1 < 2 * zp->seed8) k8 = 8 ;
		  /* A 9-mer hit has a low weight, hence a chance hit of a long seed on the genome would mask the true hits on a short target
		   * so the clusters on the short targets, already ordered, are only compared to the best cluster on a short target
		   */
		  COUNTCHROM *zps = 0 ;
		  int ks = 0 ;
		  BOOL done[2] = {FALSE, FALSE} ; /* stop at the first rejected cluster, separately on the long and on the short targets */
		  for (k = 0 ; k < kk ; k++, zp++)
		    {
		      int kz = k ;
		      int isShort = (zp->chrom & CW_SHORT) ? 1 : 0 ;  /* same coding as cw->nam */
		      COUNTCHROM *zpb = zp0 ;
		      if (done[isShort])
			continue ;
		      if (isShort)
			{
			  if (! zps) zps = zp ;
			  zpb = zps ;
			  kz = ks++ ;
			}
		      /* select best clusters */
		      if (
			  ( kz > k8 && zp->weight < zpb->weight && zp->seeds < 3) ||
			  (kz >= k8 && 3 * zp->weight < zpb->weight) ||
			  (kz < k8 && 4 * zp->weight < zpb->weight)
			  )
			{ done[isShort] = TRUE ; continue ; }
		      for (int i = zp->i1 ; i <= zp->i2 ; i++)
			{
			  HIT *up = bigArrp (hits, i, HIT) ;
			  BOOL isIntron = ((up->x1  >> NTARGETREPEATBITS )  & 0x7) ? TRUE : FALSE ;
			  if (bb->isRna < 0 && isIntron) continue ;
			  HIT *vp = bigArrayp (hits2, mm++, HIT) ;
			  *vp = *up ;
			  vp->chrom ^= (vp->read & 0x1) ;
			}
		    }
		  if (k + 4 < kk) arrayMax(countChroms) = k + 4 ;
		  if (0) arrayMax(countChroms) = 1 ;
		  arrayMax (hits2) = mm ;
		  arrayMax (aa) = arrayMax (err) = 0 ;
		  /* switch chroms and reorder */
		  if (0) hits2 = bb->hits ;
		  bb->gpu += saSort (hits2, 2) ; /* hitReadOrder */

		  if (0)  showCountChroms (countChroms) ;

		  alignDoOnePair (pp, bb, aaa, hits2, aa, err, &adaptors) ;
		}
	    }
	}
      iii += diii - 1 ;
    }
  
  bb->aligns = bigArrayHandleCopy (aaa, bb->h) ; /* resize */
  redo = FALSE ;
  if (bb->isPilot)
    { /* Fix all the parameters of the run
       *   pass 0 uses the defaults, it estimates the error rate, the nature of the run and the adaptors
       *   if errCost or isRna is modified, the estimations are repeated once using the new values
       *   then all the parameters are published in a single step and never modified
       *   finally, if bb->redoPilot is set, wholeWork codes and aligns the pilot block again,
       *     so that its reads are clipped and aligned with the same parameters as all the other blocks
       * The choices of the user are never modified
       */
      RUNPAR rq = rp ;
      long int nErr = 0, baseAligned = 0 ;
      RUNPAR rLimits = rp ;

      saPilotLimits (pp, bb, &rLimits, &baseAligned, &nErr) ; /* only consider the significant alignments */
      long int iSupport = bb->runStat.gt_ag_Support + bb->runStat.ct_ac_Support ;

      /* guess RNA/DNA on the concept that 4000 aligned bases should give us one intron support */
      if (rp.isRna != 2 && rp.isRna != -2)
	rq.isRna = (3 * baseAligned > 100000 * pp->BMAX && 4000 * iSupport < baseAligned) ? -1 : 1 ;
      if (! pp->userErrCost && rp.errCost == 4 && 100 * nErr < 1 * baseAligned)
	rq.errCost = 8 ;
      if (! rp.userAdaptors)
	{
	  ADAPTORS aa1 = {{0}} ;
	  if (saReadAdaptors (&aa1, &(bb->runStat), TRUE))
	    rq.adaptors = aa1 ;
	}
      redo = (rq.errCost != rp.errCost || (rq.isRna < 0) != (rp.isRna < 0)) ? TRUE : FALSE ;
      if (saIsShortRun (pp, bb, &(rq.adaptors)))
	{
	  saRunParShort (pp, &rq) ;
	  saRunParPublish (bb, &rq) ; /* release the other blocks */
	  bb->redoPilot = TRUE ;
	  redo = FALSE ;
	}
      else if (! redo || pass > 0)
	{
	  for (int i = 0 ; i < 2 ; i++)
	    { rq.minAli[i] = rLimits.minAli[i] ; rq.minScore[i] = rLimits.minScore[i] ; }
	  saRunParPublish (bb, &rq) ; /* release the other blocks */
	  if (redo || pp->minEntropy < 0 || /* the first pass used a low limit on the entropy of the reads */
	      rq.minAli[0] != rp.minAli[0] || rq.minScore[0] != rp.minScore[0] || memcmp (&(rq.adaptors), &codingAdaptors, sizeof (ADAPTORS)))
	    bb->redoPilot = TRUE ;
	  redo = FALSE ;
	}
      char tBuf[25], bufS[64] ;
      bufS[0] = 0 ;
      if (pp->shortLength)
	sprintf (bufS, "%s, minAli=%d on the short targets", rq.shortMode ? ", short-read library" : "", rq.minAli[1]) ;
      fprintf (stderr, "PILOT %s run %s lane %d pass %d aligned bases %ld errors %ld intron supports %ld : isRna=%d errCost=%d minAli=%d minScore=%d%s%s\n"
	       , timeBufShowNow (tBuf)
	       , dictName (pp->runDict, bb->run), bb->lane, pass
	       , baseAligned, nErr, iSupport 
	       , rq.isRna, rq.errCost, rq.minAli[0], rq.minScore[0]
	       , bufS
	       , redo || bb->redoPilot ? " REDO" : ""
	       ) ;
      rp = rq ;
      adaptors = rp.adaptors ;
      bb->isRna = rp.isRna ;
      bb->errCost = rp.errCost ;
    }
  
  if (redo)
    { /* forget the results of the previous pass */
      bb->runStat = *s0 ;
      bb->runStat.p.minAli = rp.minAli[0] ;

      bb->runStat.insertLengthDistribution = arrayHandleCreate (1024, long int, bb->h) ;
      if (bb->errors)
	bb->errors = arrayReCreate (bb->errors, 256, int) ;

      bb->nAli = bb->aliDx = bb->aliDa = 0 ;
      ac_free (h) ;  /* hits, aaa ... are recreated below */

      pass++ ;
      goto secondPass ;
    }
  bigArrayDestroy (bb->hits) ; bb->hits = 0 ;
#ifdef USE_GPU9999
  saGPUFreeHostBuffer (bb->sms->base) ;
  bb->sms->base = 0 ;
#endif
  
  bigArrayDestroy (bb->sms) ; bb->sms = 0 ;
  bb->hits = bb->sms = 0 ;
  
  ac_free (h) ;
  if (0) showPairs (0) ; /* for compile happiness */

  return ;
} /* saAlignDo */

/**************************************************************/
/**************************************************************/
/**************************************************************/

