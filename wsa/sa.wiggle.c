/*
 * sa.wiggle.c

 * This module is part of the sortalign package
 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH
 * Created April 18, 2025

 * This code is public.

 * This module implements all operations related
 * to the "wiggle" coverage plots
 *   construction of the different types of wiggle
 *   evaluation of gene expression
 *   annotating transcripts starts and ends
 *
 */
/* #define ARRAY_CHECK */

#define WIGGLETYPEMAX 2 /* strand */
#include "sa.h"
#include "wiggle.h"
#include "wig.h"
#include "peaks.h"
#include "fastItoA.h"
#include <fcntl.h>  // for O_WRONLY if using write()
#include <unistd.h> // for write()

/*************************************************************************************/

static void wiggleCumulate (BigArray aaa, BigArray aa)
{
  WSEG *up, *vp ;
  long int iMax = bigArrayMax (aa), iiMax = bigArrayMax (aaa) ;
  if (iMax)
    {
      saSort (aa, 1) ;
      up = bigArrayp (aaa, iMax + iiMax - 1, WSEG) ; /* make room */
      up = bigArrp (aaa, iiMax, WSEG) ;
      vp = bigArrp (aa, 0, WSEG) ;
      memcpy (up, vp, iMax * sizeof (WSEG)) ;
      bigArrayMax (aa) = 0 ;
    }
  return ;
} /* wiggleCumulate */
  
/**************************************************************/
#define STEP1 1  
static int wiggleCreate (const PP *pp, BB *bb)
{
  ALIGN *ap ;
  BOOL wiggleEnds = pp->wiggleEnds ;
  long int ii, iMax = bigArrayMax (bb->aligns) ;
  int nsw = 0 ;
  int chrom = 0 ;
  BigArray wig = 0, wigL = 0, wigR = 0, wigP = 0, wigNU = 0 ;
  int chromMax = pp->bbG.lastBigSeq ;  /* there is no wiggle for the short targets */
  Array wiggles = bb->wiggles = arrayHandleCreate (2 * chromMax, BigArray, bb->h) ;
  Array wigglesL = bb->wigglesL = arrayHandleCreate (2 * chromMax, BigArray, bb->h) ;
  Array wigglesR = bb->wigglesR = arrayHandleCreate (2 * chromMax, BigArray, bb->h) ;
  Array wigglesP = bb->wigglesP = arrayHandleCreate (2 * chromMax, BigArray, bb->h) ;
  Array wigglesNU = bb->wigglesNU = arrayHandleCreate (2 * chromMax, BigArray, bb->h) ;
  const int step = (STEP1 == 1 ? 1 : pp->wiggle_step) ;  /* examples s=10, 5, 1 */
  const int demiStep = (step - 1)/2 ;
  const int endLength = 30 / step ;

  if (iMax)
    for (ii = 0, ap = bigArrp (bb->aligns, 0, ALIGN) ; ii < iMax ; ap++, ii++)
      {
	int nRepeats = ap->nTargetRepeats ? ap->nTargetRepeats : 1 ;
	long int mult = bb->multiplicity ? arr (bb->multiplicity, ap->read, int) : 1 ; /* number of identical reads merged in this read */
	long int weight = (720 * mult) / nRepeats ;
	int targetClass = ap->targetClass ;
	
	switch (targetClass)
	  {
	  case 'G':
	  case 'M':
	  case 'C':
	    break ;
	  default:
	    continue ;
	  }
	if (weight)
	  {
	    BOOL isRead2 = ap->read & 0x1 ? TRUE : FALSE ;
	    int a1 = ap->a1 ;
	    int a2 = ap->a2 ;
	    int x1 = (ap->x1 == ap->chainX1 ? ap->x1 : 0) ;
	    int x2 = (ap->x2 == ap->chainX2 ? ap->x2 : ap->readLength) ;
	    int w1 = (a1 + demiStep)/step ;
	    int w2 = (a2 + demiStep)/step ;
	    int aChrom = ap->chrom ^ (ap->read & 0x1) ; 
	    if (0) aChrom ^= 0x1 ; /* negative run */
	    
	    /*  chr 0  read 0 faux,
	     *  chr 0 read 1 ok
	     *  chr 1 read 1 faux
	     *  chr 1 read 0 ok
	     */
	    if (0 && !(ap->chrom & 0x1)) continue ;
	    if (0 && (ap->read & 0x1)) continue ;
	    if (0 &&  ((ap->chrom ^ ap->read) & 0x1)) continue ; 
	    if (chrom != aChrom)
	      {
		nsw++ ;
		wig = 0 ;
		chrom = aChrom ;
		if (*dictName (pp->bbG.dict, chrom >> 1) == 'G' ||
		    *dictName (pp->bbG.dict, chrom >> 1) == 'M' ||
		    *dictName (pp->bbG.dict, chrom >> 1) == 'C'
		    )
		  {
		    wig = array (wiggles, chrom, BigArray) ;
		    if (! wig)
		      wig = array (wiggles,  chrom, BigArray) = bigArrayHandleCreate (100000, WSEG, bb->h) ;
		    wigP = array (wigglesP, chrom, BigArray) ;
		    if (! wigP)
		      wigP = array (wigglesP,  chrom, BigArray) = bigArrayHandleCreate (100000, WSEG, bb->h) ;
		    wigNU = array (wigglesNU, chrom, BigArray) ;
		    if (! wigNU)
		      wigNU = array (wigglesNU,  chrom, BigArray) = bigArrayHandleCreate (100000, WSEG, bb->h) ;
		  }
		if (wiggleEnds)
		  {
		    if (*dictName (pp->bbG.dict, chrom >> 1) == 'G' ||
			*dictName (pp->bbG.dict, chrom >> 1) == 'M' 
			)
		      {
			wigL = array (wigglesL, chrom, BigArray) ;
			if (! wigL)
			  wigL = array (wigglesL,  chrom, BigArray) = bigArrayHandleCreate (100000, WSEG, bb->h) ;
			wigR = array (wigglesR, chrom, BigArray) ;
			if (! wigR)
			  wigR = array (wigglesR,  chrom, BigArray) = bigArrayHandleCreate (100000, WSEG, bb->h) ;
		      }
		  }
	      }
	    
	    if (pp->wiggleEnds && x1 == ap->leftClip + 1)
	      {
		if (wigL && wigR && w1 < w2)
		  {
		    BigArray wig = isRead2 ? wigR : wigL ;
		    WSEG *wp = bigArrayp (wig, bigArrayMax (wig), WSEG) ;
		    wp->pos = w1 ; wp->ln = endLength ; wp->weight = weight ;
		  }
		if (wigL && wigR && w1 > w2 && w1 >= endLength)
		  {
		    BigArray wig = isRead2 ? wigR : wigL ;
		    WSEG *wp = bigArrayp (wig, bigArrayMax (wig), WSEG) ;
		    wp->pos = w1 - endLength ; wp->ln = endLength ; wp->weight = weight ;
		  }
	      }
	    
	    if (wigP && w1 > 10 && w1 > endLength &&  x1 > ap->leftClip + 25)
	      {
		WSEG *wp = bigArrayp (wigP, bigArrayMax (wigP), WSEG) ;
		if (w1 < w2) { wp->pos = w1 - endLength ; wp->ln = endLength ; }
		else { wp->pos = w1 ; wp->ln = endLength ; }
		wp->weight = weight ;
	      }
	    if (wigP && w2 > 10 && w2 > endLength &&  x2 < ap->rightClip - 25)
	      {
		WSEG *wp = bigArrayp (wigP, bigArrayMax (wigP), WSEG) ;
		if (w1 < w2) { wp->pos = w2 ; wp->ln = endLength ; }
		else { wp->pos = w2 - endLength ; wp->ln = endLength ; }
		wp->weight = weight ;
	      }
	    if (wig && ap->nTargetRepeats == 1)
	      {
		WSEG *wp = bigArrayp (wig, bigArrayMax (wig), WSEG) ;
		if (w1 > w2) { int w0 = w1 ; w1 = w2 ; w2 = w0 ; }
		wp->pos = w1 ; wp->ln = w2 - w1 + 1 ; wp->weight = weight ;
		if (w1 < 0) messcrash ("bad w1 in wiggleCreate") ;
	      }
	    if (wigNU && ap->nTargetRepeats > 1)
	      {
		WSEG *wp = bigArrayp (wigNU, bigArrayMax (wigNU), WSEG) ;
		if (w1 > w2) { int w0 = w1 ; w1 = w2 ; w2 = w0 ; }
		wp->pos = w1 ; wp->ln = w2 - w1 + 1 ; wp->weight = weight ;
	      }
	  }
      }
  
  return  arrayMax (wiggles) ;
} /* wiggleCreate */

/*************************************************************************************/
#ifdef JUNK
static long int wigCumul (BigArray wig)
{
  long int ii, nn = 0 ;
  WSEG *wp = wig ? bigArrp (wig, 0, WSEG) : 0 ;
  long int iMax = wig ? bigArrayMax (wig) : 0 ;
  
  for (ii = 0 ; ii < iMax ; ii++, wp++)
    nn += wp->ln * wp->weight ;
  return nn / 72 ;
}
#endif

void saWiggleCumulate (const PP *pp, BB *bb)
{
  Array ppWiggles = 0 ;
  Array ppScratches = 0 ;
  Array bbWiggles = 0 ;
  int chromMax = pp->bbG.lastBigSeq ;  /* there is no wiggle for the short targets */
  int iwMax = wiggleCreate (pp, bb) ; /* max number of bb->wiggles */
  BOOL useScratch = pp->useScratch ;

  if (iwMax > 2 * chromMax) messcrash ("iwMax too large ?") ;

  for (int type = 0 ; type < (pp->wiggleEnds ? 5 : 1) ; type++)
    {
      switch (type)
	{
	case 0:
	  ppWiggles = pp->wiggles ;
	  ppScratches = pp->scratches ;
	  bbWiggles = bb->wiggles ;
	  break ;
	case 1:
	  ppWiggles = pp->wigglesL ;
	  ppScratches = pp->scratchesL ;
	  bbWiggles = bb->wigglesL ;
	  break ;
	case 2:
	  ppWiggles = pp->wigglesR ;
	  ppScratches = pp->scratchesR ;
	  bbWiggles = bb->wigglesR ;
	break ;
	case 3:
	  ppWiggles = pp->wigglesP ;
	  ppScratches = pp->scratchesP ;
	  bbWiggles = bb->wigglesP ;
	break ;
	case 4:
	  ppWiggles = pp->wigglesNU ;
	  ppScratches = pp->scratchesNU ;
	  bbWiggles = bb->wigglesNU ;
	break ;
	}
      
      iwMax = bbWiggles ? arrayMax (bbWiggles) : 0 ;
      if (! iwMax) continue ;
      if (iwMax > 2 * chromMax)
	messcrash ("Too many bbWigggles type %d :: %d >= %d", type, iwMax, 2*chromMax) ;
      if (useScratch)
	{
	  SCR *sp0 = arrayp (ppScratches, 0, SCR) ;
	  for (int iw = 0 ; iw < iwMax ; iw++)
	    {
	      BigArray aa = array (bbWiggles, iw, BigArray) ;
	      if (aa)
		{
		  SCR scr = array (ppScratches, 2 * bb->run * chromMax + iw, SCR) ;
		  if (! scr)
		    scr = array (ppScratches, 2 * bb->run * chromMax + iw, SCR) = scratchCreate (0, pp->h) ;
		  saSort (aa, 1) ;
		  scratchPut (scr, aa) ;
		  arrayMax (aa) = 0 ;
		}
	    }
	  SCR *sp1 = arrayp (ppScratches, 0, SCR) ;
	  if (sp1 != sp0)
	    messcrash ("pp->scratches was relocalized which is not allowed here because of multithreading") ;
	}
      else
	{
	  BigArray *ap0 = arrayp (ppWiggles, 0, BigArray) ;
	  for (int iw = 0 ; iw < iwMax ; iw++)
	    {
	      BigArray aa = array (bbWiggles, iw, BigArray) ;
	      if (aa)
		{
		  BigArray aaa = array (ppWiggles, 2 * bb->run * chromMax + iw, BigArray) ;
		  if (! aaa)
		    aaa = array (ppWiggles, 2 * bb->run * chromMax + iw, BigArray) = bigArrayHandleCreate (10000, WSEG, pp->h) ;
		  wiggleCumulate (aaa, aa) ;
		}
	    }
	
	  BigArray *ap1 = arrp (ppWiggles, 0, BigArray) ;
	  if (ap1 != ap0)
	    messcrash ("pp->wiggles was relocalized which is not allowed here because of multithreading") ;
	}
    }
  
  return ;
} /* saWiggleCumulate */

/**************************************************************/

#define BUF_SIZE (1 * 1024 * 1024)  // 4MB - tune based on your system/disk and << pthread_create stack default size 4M 

#ifdef JUNK
static void exportToFile (const char *fNam)
{
  
  /* Loop over your millions of numbers */
  for (;;/* each unsigned int n */)
    {
      int n = 0 ;
      int len = fast_itoa_nl_table(buf + pos, n) ;
      pos += len ;
      break ;
      if (pos >= BUF_SIZE - 12) {  // Flush if near full (safety margin for max line)
	if (fwrite(buf, pos, 1, fp) != 1) { /* error */ }
	pos = 0;
      }
    }

  /* Flush remainder */
    if (pos > 0)
      {
        if (fwrite(buf, pos, 1, fp) != 1) { /* error */ }
      }

    // Optional: fflush(fp); or fsync(fileno(fp)); if you need immediate disk write
    fclose(fp);
}
#endif


static inline int fast_itoa_nl(char *buf, int val)
{
    char *p = buf;

    if (val < 0) {
        *p++ = '-';
        val = -val;
    }

    if (val == 0) {
        *p++ = '0';
    } else {
        char tmp[10];
        int i = 0;
        while (val > 0) {
            tmp[i++] = '0' + val % 10;
            val /= 10;
        }
        while (i--) *p++ = tmp[i];
    }

    *p++ = '\n';
    return p - buf;           // bytes written
}


/* segC is only set in unstranded libraries, to cumulate the coverage of each segment on both strands */
static void wiggleExportOne (const PP *pp, int nw, int type, WIG *wigp, BigArray segC, AC_HANDLE hPair)
{
  AC_HANDLE hs = ac_new_handle () ;
  Array wiggles = 0 ;
  Array scratches = 0 ;
  BigArray wsegs = 0 ;
  int chromMax = pp->bbG.lastBigSeq ;  /* there is no wiggle for the short targets */
  int run = nw / (2 * chromMax) ;
  int chrom = (nw % (2 * chromMax)) ;
  char flip = saRunStrand (pp, run) < 0 ? 0x1 : 0x0 ;  /* same rule as for the introns */
  char strand = ( nw & 0x1) ^ flip ? 'r' : 'f' ;
  long int iMax = 0 ;
  long int cumuls[8] = {0} ;
  BigArray geneC = 0 ;
  BigArray geneB = 0 ;
  const char *typeNam ;
  char wigStrand = (strand == 'f' ? 0x0 : 0x1) ;
  BOOL wantPeaks = FALSE ;
  BOOL wantAutocorrel = FALSE ;
  
  switch (type)
    {
    case 0:

      typeNam = (strand == 'f' ? "u.f" : "u.r") ;
      wiggles = pp->wiggles ;
      scratches = pp->scratches ;
      wantPeaks = TRUE ;
      wantAutocorrel = TRUE ;
      if (1)
	{
	  geneB = pp->geneBoxes ? array (pp->geneBoxes, chrom >> 1, BigArray) : 0 ;
	  geneC = pp->geneCounts ? array (pp->geneCounts, nw, BigArray) : 0 ;
	}
      
      break ;
      
    case 1:
      typeNam = (strand == 'f' ? "u.ELF" : "u.ERR") ;
      wiggles = pp->wigglesL ;
      scratches = pp->scratchesL ;
      break ;
      
    case 2:
      typeNam = (strand == 'f' ? "u.ERF" : "u.ELR") ;
      wiggles = pp->wigglesR ;
      scratches = pp->scratchesR ;
      wantPeaks = TRUE ;
      break ;
      
    case 3:
      typeNam = (strand == 'f' ? "pp.f" : "pp.r") ;		 
      wiggles = pp->wigglesP ;
      scratches = pp->scratchesP ;
      wantPeaks = TRUE ;
      break ;
      
    case 4:
      typeNam = (strand == 'f' ? "nu.f" : "nu.r") ;		 
      wiggles = pp->wigglesNU ;
      scratches = pp->scratchesNU ;
      wantPeaks = TRUE ;
      break ;
    }
  if (pp->useScratch)
    {
      SCR scr = array (scratches, nw, SCR) ;
      wsegs = scr ? scratchWhole (scr, 0, WSEG, hs) : 0 ;
    }
  else
    wsegs = array (wiggles, nw, BigArray) ;
  iMax = wsegs ? bigArrayMax (wsegs) : 0 ;
  if (! iMax)
    goto done ;   

  const char *chromNam = dictName (pp->bbG.dict, chrom >> 1) + 2 ; 
  const char *runNam = dictMax (pp->runDict) < run || ! run ? "runX" : dictName (pp->runDict, run) ;

  char *fNam = hprintf (hs, "%swiggles/%s.%s.%s", pp->outFileName, runNam, chromNam, typeNam) ;

  /* create the wig at resolution 1, count the genes, compress, export */
  WIG wig = 0 ;
  if (hPair && wantAutocorrel)
    {
      wig = wigCreate (runNam, chromNam, 1, hPair) ;
      *wigp = wig ;
    }
  else
    wig = wigCreate (runNam, chromNam, 1, hs) ;
  wigFeed (wig, wsegs, 720) ;

  if (wantPeaks && pp->peaks)
    {
      wigFindPeaks (wig, pp->min_peak_coverage) ;
      wigExportPeaks (wig, fNam, pp->gzo) ;
    }

  //   wigStrandShift (wigPlus, wigMinus) ;
  if (geneB)
    {
      memset (cumuls, 0, sizeof (cumuls)) ;
      if (segC)
	wigSegmentCumuls (wig, geneB, segC, cumuls) ;
      else
	wigCountGenes (wig, geneB, geneC, cumuls, wigStrand) ;
      arr (pp->cdss, nw, long int) += cumuls[4];
      arr (pp->utrs, nw, long int) += cumuls[2] ;
      arr (pp->intronics, nw, long int) += cumuls[1] ;
      arr (pp->intergenics, nw, long int) += wig->nBp - cumuls[1] - cumuls[2] - cumuls[4] ;
    }
  
  arr (pp->wiggleCumuls, nw, long int) += wig->nBp ;
  wigCompress (wig, pp->wiggle_step) ; /* set step, reset scale = 1*/

  if (! pp->noWig)
    {
      if (pp->bigWig)
	wigExportBigWig (wig, fNam, pp->indexName) ;
      else if (pp->wigBF)
	wigExportBF (wig, fNam, pp->gzo) ;
      else if (pp->wigAZ)
	wigExportAZ (wig, fNam) ;
    }
  
 done:
  ac_free (hs) ;
  return ;
} /* wiggleExportOne */

/**************************************************************/

static void wiggleExportPair (const PP *pp, int nw, int type)
{
  if (type)
    {
      wiggleExportOne (pp, nw    , type, 0, 0, 0) ;   /* f strand */
      wiggleExportOne (pp, nw + 1, type, 0, 0, 0) ;   /* r strand */
    }
  else if (type == 0) /* unique forward or reverse */
    {         /* in this case only exportOne allocates aaa on hPair */
      WIG waF = 0, waR = 0 ;
      AC_HANDLE hPair = ac_new_handle () ;

      int chromMax = pp->bbG.lastBigSeq ;  /* there is no wiggle for the short targets */
      int run = nw / (2 * chromMax) ;
      int chrom = (nw % (2 * chromMax)) ;
      BigArray geneB = pp->geneBoxes ? array (pp->geneBoxes, chrom >> 1, BigArray) : 0 ;
      BigArray geneC = pp->geneCounts ? array (pp->geneCounts, nw, BigArray) : 0 ;
      BigArray segC = 0 ;

      /* unstranded library: the genes collect the reads of both strands */
      if (geneB && geneC && saRunStrand (pp, run) == 0)
	segC = bigArrayHandleCreate (bigArrayMax (geneB), long int, hPair) ;

      wiggleExportOne (pp, nw,     0, &waF, segC, hPair) ;   /* f strand */
      wiggleExportOne (pp, nw + 1, 0, &waR, segC, hPair) ;   /* r strand */
      if (segC)
	wigCountGenesUnstranded (geneB, geneC, segC) ;

      CST cst = pp->csts ? array (pp->csts, nw, CST) : 0 ;
      if (cst && waF && waR)
	cisTransFeed (cst, pp->wiggle_step, waF, waR) ;
      ac_free (hPair) ;
    } 
  return ;
} /* wiggleExportPair */

/**************************************************************/

void wiggleExportAgent (const void *vp)
{
  const PP *pp = vp ;
  int nw ;
  
  while (channelGet (pp->wwChan, &nw, int))
    {
      wiggleExportPair (pp, nw, 0) ;
      if (pp->wiggleEnds)
	{
	  wiggleExportPair (pp, nw, 1) ;
	  wiggleExportPair (pp, nw, 2) ;
	  wiggleExportPair (pp, nw, 4) ;  /* non unique */
	  wiggleExportPair (pp, nw, 3) ;  /* partiel */
	}
      channelPut (pp->wwDoneChan, &nw, int) ;
    }
  channelCloseSource (pp->wwDoneChan) ;
  return ;
} /* wiggleExportAgent */

/**************************************************************/
/**************************************************************/

typedef struct gcStruct {
  int gene, run ;
  long int boxCount, exonCount ; 
} __attribute__((aligned(16))) GC ;

/**************************************************************/

static int gcOrder (const void *va, const void *vb)
{
  const GC *up = va ;
  const GC *vp = vb ;
  long int n ;
  
  n = up->gene - vp->gene ; if (n) return n > 0 ? 1 : -1 ;
  n = up->run - vp->run ; if (n) return n > 0 ? 1 : -1 ;

  return 0 ;
} /* gcOrder */

/**************************************************************/

static float geneIndex (const PP *pp, GC *gc)
{
  int run = gc->run ;
  RunSTAT *rs = arrayp (pp->runStats, run, RunSTAT) ;
  double wall = 1 ;
  // double logDeux = log((double)2.0) ;
  // BOOL isLow = FALSE ;
  float index = 0 ;  /* depends on total counts */
  // double damper = 1000 ; /* damper in bp */
  int geneLength = 3000 ;
  long int average_read_ln = (rs->p.nBase1 + rs->p.nBase2) /(1L + rs->p.nReads) ;
  int ln = geneLength ;
  int accessibleLength = 5000 ;
  // double z, abp, bp, genomicKb ;

  
  if (rs->accessibleLength8kb > 0)
    accessibleLength = rs->accessibleLength8kb ;
  else if (rs->accessibleLength8kb > 0)
    accessibleLength = rs->accessibleLength8kb ;

  if (ln < 20)
    ln = 1000 ;
  if (average_read_ln < 35)    /* we cannot usefully map shorter reads */
    average_read_ln = 35 ;
  if (ln > accessibleLength)
    ln = accessibleLength ;
  
  /*
    if (gx->isMicroRNA) { ln = 1000 ;  average_read_ln = 35 ; }
    if (gx->isMA)
    {
    ln = ln0 = average_read_ln = gx->isMA ;
    }
  */

  if (rs->nBaseAligned1 + rs->nBaseAligned2 < (0x1 << 23)) /* 8M */
    return -999 ;
  if (gc->boxCount < 100000)  /* 100 kbases */
    return -999 ;
  
  if (rs->p.nPairs)
    wall *= 2 ;



#ifdef JUNK
  z = 5.0/100.0 ;          /* dromadaire */
      genomicKb = rc->genomicKb - z * rc->targetKb ;
      if (genomicKb < 0) 
	genomicKb = 0 ;
      genomicKb = gx->seaLevel * genomicKb / 3 ;  
      if (rc->DGE || gx->DGE || rc->pA == 1 || (!rc->pA && gx->pA == 1)) genomicKb /= 10 ;      /* total, 90% go to introns and should not be attributed to genomic contamination */

      if (rc->intergenicKb)
	genomicKb = rc->intergenicKb * gx->seaLevel/3 ; /* was 0.4 seaLevel * rc->intergenicKb, sellevel default == 3 */
      if (rc->intergenicKb > rc->prunedTargetKb)  /* 2020_01_27 we are facing a DNA-seq experiment */
	genomicKb *= 2 ;
      noise_bp = ln0 * genomicKb/gx->genomeLengthInKb ;  /* here use the true length of the sequence, do not staturate at 3kb  */
     
      noise_tags = noise_bp/average_read_ln ;
      if (noise_tags < 10)
	noise_bp = 3 * noise_tags ;
      else if (noise_tags > 500)
	noise_bp = 1.2828 * noise_tags ;
      else
	noise_bp = noise_tags  + 6.3245 * sqrt (noise_tags) ;
      noise_bp *= average_read_ln ;
      noise_tags = noise_bp/average_read_ln ;
    }

  /* mieg: 2011_03_14 we try to substract the genomic noise
   * note that we should measure the effective length rather than rely on annotations
   * CF Double stranded or star-seq normalisation is supposed to yield a more uniform coverage
   * and may also influence the index is some way or other
   */
  index = -999 ;

  bp = 1000 * dc->kb - noise_bp ;  
  abp = 1000 * (rc->prunedTargetKb + rc->intergenicKb * gx->seaLevel/3.0) ; /* 2020_01_27 add the intergenic tags to the denominator */
  bonusTags = dc->tags - noise_tags - wall ;

  /****************** new method 2013_04_13
   * we separate damping the (quantized)  number of tags 
   * from the denominator, normalizing the size of the genes and the run
   * for large counts, the formula is not modified
   * for zero counts, the low value is around 7 for 60M reads (Rhs844)
   */

  if (! (LEMING && isIntron)) /* new method 2013_04_13*/
    {
      double tt ;
      int lf ;

      if (bonusTags < 0)
	{ 
	  isLow = TRUE ;
	  *isLowp = TRUE ;
	}
      else
	*isLowp = FALSE ;

      if (gx->isMA)
	lf = 0 ;
      else if (rc->fragmentLength)
	lf = rc->fragmentLength ;
      else
	lf = 300 ; /* assumed length of the fragment, we should have measured it */ 

      z = 1.0E12/ ((ln - lf > lf ? ln - lf : lf) * abp) ;
      
      if (1) /* excellent change: OS and Fav d not change, EF HREF HROS go up one point */
	{ /* 2013_07_31 revert to previous method */
	  bp = 1000 * dc->kb - noise_bp ;  
	  tt = bp/average_tag_ln ; z *= average_tag_ln ;
	  if (tt < 0) tt = 0 ; 
	  damper = 5 ;
	  if (1) damper = 3 ; /* SEQC2 test 2021_09_03 */
	  damper = 4 ; /* 2023_09_21, so if tt=0 log((tt+sqrt(damper +tt^2)/2)=log(1)=0 */
	}

      if(gx->isMA) damper = 9 ; /* because we count a local coverage, not a number of reads */
      index = (log(( tt + sqrt (damper  + tt * tt))/((double)2.0)) + log(z))/logDeux ;	 
      if (! rc->zeroIndex)
	{
	  /* mieg 2023_09_21: rc->zero cannot depend on the particular gene 
	   * i choose 2kb
	   */
	  z = 1.0E12/ (2000 * abp) ; z *= average_tag_ln ; 
	  rc->zeroIndex = (log(sqrt(damper)/2.0) + log(z))/logDeux ; 
	}
      index += rc->shift_expression_index ;
      return index ;
    }

  index += rc->shift_expression_index ;



#endif
  
  return index ;
} /* geneIndex */

/**************************************************************/

static GeneCounts wiggleExportGeneCounts (const PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  int nw ;
  int wMax = pp->wiggles ? arrayMax (pp->wiggles) : arrayMax (pp->scratches) ;
  int chromMax = pp->bbG.lastBigSeq ;  /* there is no wiggle for the short targets */
  BigArray allGeneC ;
  long int igc = 0, jgc, igcMax = 0, nnn = 0 ;
  GC *gc, *gc2 ; 
  char tBuf[25] ;
  GeneCounts gcs = {0} ;
  int ngenes = 0 ;
  
  fprintf (stderr, "%s: start geneCounts export\n", timeBufShowNow (tBuf)) ;
  
  allGeneC = bigArrayHandleCreate (1000000, GC, h) ;
  for (nw = 0 ; nw < wMax ; nw++)
    {
      BigArray geneC = array (pp->geneCounts, nw, BigArray) ;
      int run = nw / (2 * chromMax) ;
      long int gCMax = geneC ? bigArrayMax (geneC) : 0 ;
      int gene ;
      long int *xp ;
      if (gCMax)
	for (gene = 0, xp = bigArrp (geneC, 0, long int) ; gene < gCMax ; gene += 2, xp+=2)
	  if (*xp > 0)
	    {
	      gc = bigArrayp (allGeneC, igcMax++, GC) ;
	      gc->gene = gene >> 1 ;
	      gc->run = run ;
	      gc->exonCount += xp[0] ;
	      gc->boxCount += xp[1] ;
	    }
    }
  if (igcMax)
    {
      bigArraySort (allGeneC, gcOrder) ;
      for (igc = jgc = 0, gc = bigArrp (allGeneC, 0, GC), gc2 = gc ; igc < igcMax ; igc++, gc++)
	{
	  if (gc2->gene != gc->gene || gc2->run != gc->run)
	    {
	      gc2++ ; jgc++ ;
	      if (gc2 < gc) *gc2 = *gc ;
	    }
	  else if (gc2 < gc)
	    {
	      gc2->exonCount += gc->exonCount ;
	      gc2->boxCount += gc->boxCount ;
	    }
	}
      igcMax = bigArrayMax (allGeneC) = jgc + 1 ;  /* drop the records which were merged */

      
      ACEOUT ao = aceOutCreate (pp->outFileName, "geneCounts.tsf", pp->gzo, h) ;
      aceOutDate (ao, "##", "Gene counts") ;
      aceOutf (ao, "#Gene\tRun\tFormat\tGene_coverage\tExons_Xocoverage\n") ;

      Array geneCoords = pp->geneCoords ;
      GBX *gCo = 0 ;
      int gbxMax = geneCoords ? arrayMax (geneCoords) : 0 ;
      
      if (bigArrayMax(allGeneC))
	for (igc = jgc = 0, gc = bigArrp (allGeneC, 0, GC), gc2 = gc ; igc < igcMax ; igc++, gc++)
	  if (gc->gene && gc->boxCount)
	    {
	      nnn+= gc->boxCount ; ngenes++ ;
	      gCo = gc->gene < gbxMax ? arrp (geneCoords, gc->gene, GBX) : 0 ;
	      aceOutf (ao, "%s\t%s\ttiifii\t%s\t%d\t%d\t%.2f\t%ld\t%ld\n"
		       , dictName (pp->geneDict, gc->gene)
		       , dictName (pp->runDict, gc->run)
		       , gCo && gCo->chrom ? dictName (pp->bbG.dict, gCo->chrom) : "-"
		       , gCo ? gCo->a1 : 0, gCo ? gCo->a2 : 0
		       , geneIndex (pp, gc)
		       , gc->boxCount/720, gc->exonCount/720
		       ) ;
	    }
    }
  
  fprintf (stderr, "%s: stop geneCounts export %d genes with total count %ld\n", timeBufShowNow (tBuf), ngenes, nnn/720) ;
  ac_free (h) ;
  return gcs ;
} /* wiggleExportGeneCounts */

/**************************************************************/
/**************************************************************/

static void wiggleExportWiggleStats (PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  int wMax =  pp->wiggles ? arrayMax (pp->wiggles) : arrayMax (pp->scratches) ;
  int chromMax = pp->bbG.lastBigSeq ;  /* there is no wiggle for the short targets */
  long int nnn = 0 ;
  ACEOUT ao = aceOutCreate (pp->outFileName, "wiggleCumuls.tsf", pp->gzo, h) ;
  aceOutDate (ao, "##", "wiggleCumuls in Million Bases") ;
  aceOutDate (ao, "#", "Target\tRun\tFormat\tCumul\tCDS\tUTR\tIntronic\tIntergenic in Bases") ;
  static int n720 = 720 ;
  
  /* export the wiggle cumuls per run. chromosome, strand */
  for (int nw = 0 ; nw < wMax ; nw++)
    {
      CST cst = array (pp->csts, nw, CST) ;
      int run = nw / (2 * chromMax) ;
      int chrom = (nw % (2 * chromMax)) ;
      char strand = ( nw & 0x1) ? 'r' : 'f' ;
      long int cumul = array (pp->wiggleCumuls, nw, long int) ;
      long int cds = array (pp->cdss, nw, long int) ;
      long int utr = array (pp->utrs, nw, long int) ;
      long int intronic = array (pp->intronics, nw, long int) ;
      long int intergenic = array (pp->intergenics, nw, long int) ;

      if (cumul)
	{
	  const char *chromNam = dictName (pp->bbG.dict, chrom >> 1) ;
	  const char *runNam = dictName (pp->runDict, run) ;

	  RunSTAT *rc = arrayp (pp->runStats, run, RunSTAT) ;
	  if (! rc->cst) rc->cst = cisTransCreate (5010, 0) ;
	  if (cst && cst->nu) cisTransCumulate (rc->cst, cst) ;
	  rc->wiggleCumul += cumul ;
	  rc->cds += cds ;
	  rc->utr += utr ;
	  rc->intronic += intronic ;
	  rc->intergenic += intergenic ;
	  nnn += cumul ;
	  aceOutf (ao, "%s.%c\t%s\tiiiii\t%ld\t%ld\t%ld\t%ld\t%ld\n"
		   , chromNam, strand
		   , runNam
		   , cumul / n720 
		   , cds/n720, utr/n720, intronic / n720 , intergenic / n720 
		   ) ;
	}
    }

  /* export the cumul per run and globally */
  pp->wiggleCumul = 0 ;
  pp->cds = 0 ;
  pp->utr = 0 ;
  pp->intronic = 0 ;
  pp->intergenic = 0 ;
  for (int run = 1 ; run <= dictMax (pp->runDict) ; run++)
    {
      RunSTAT *rc = arrayp (pp->runStats, run, RunSTAT) ;

      rc->wiggleCumul /= n720 ;
      rc->utr /= n720 ;
      rc->cds /= n720 ;
      rc->intronic /= n720 ;
      rc->intergenic /= n720 ;
      
      pp->wiggleCumul += rc->wiggleCumul ;
      pp->cds += rc->cds ;
      pp->utr += rc->utr ;
      pp->intronic += rc->intronic ;
      pp->intergenic += rc->intergenic ; 

      const char *runNam = dictName (pp->runDict, run) ;
      
      aceOutf (ao, "%s\t%s\tiiiii\t%ld\t%ld\t%ld\t%ld\t%ld\n"
	       , "Any"
	       , runNam
	       , rc->wiggleCumul
	       , rc->cds
	       , rc->utr
	       , rc->intronic
	       , rc->intergenic
	       ) ;

      if (rc->cst)
	{
	  AC_HANDLE h3 = ac_new_handle () ;
	  cisTransNormalize (rc->cst) ;
	  char *fNam3 = hprintf (h3, "%s%s.strand_shift", pp->outFileName, runNam) ;
	  ACEOUT ao3 = aceOutCreate (fNam3, 0, FALSE, h3) ;
	  cisTransExport (rc->cst, ao3) ;
	  ac_free (h3) ;
	  
	  rc->bestShift = rc->cst->bestShift ;
	  rc->bestUv = rc->cst->bestUv ;
	}
    }
  
  ac_free (h) ;
  return ;
} /* wiggleExportWiggleStats */

/**************************************************************/
/**************************************************************/

void saWiggleInit (PP *pp, int nAgents)
{
  AC_HANDLE h = pp->h ;
  int wMax = pp->wiggles ? arrayMax (pp->wiggles) : arrayMax (pp->scratches) ;
  BOOL debug = FALSE ;

  nAgents = nAgents > 32 ? 32 : nAgents ;
  
  pp->wiggleCumuls = arrayHandleCreate (wMax, long int, h) ;
  pp->cdss = arrayHandleCreate (wMax, long int, h) ;
  pp->utrs = arrayHandleCreate (wMax, long int, h) ;
  pp->csts = arrayHandleCreate (wMax, CST, h) ;
  pp->intronics = arrayHandleCreate (wMax, long int, h) ;
  pp->intergenics = arrayHandleCreate (wMax, long int, h) ;

  /* initialize now to prevent any race condition on arrayMax */
  arrayMax (pp->csts) = wMax - 1 ;
  arrayMax (pp->wiggleCumuls) = wMax - 1 ;
  arrayMax (pp->cdss) = wMax - 1 ;
  arrayMax (pp->utrs) = wMax - 1 ;
  arrayMax (pp->intronics) = wMax - 1 ;
  arrayMax (pp->intergenics) = wMax - 1 ;
  
  if (pp->geneBoxes)
    pp->geneCounts = arrayHandleCreate (wMax, Array, h) ;

  for (int k = 0 ; k < wMax ; k++)
    array (pp->csts, k, CST) = cisTransCreate (5010, 0) ;

  /* parallelize: create the synchronization channels */
  pp->wwChan = channelCreate (wMax + 1, int, h) ;
  channelDebug (pp->wwChan, debug, "wwChan") ;
  pp->wwDoneChan = channelCreate (wMax+1, int, h) ;
  channelDebug (pp->wwDoneChan, debug, "wwChan") ;

  channelAddSources (pp->wwDoneChan, nAgents) ;

  for (int ii = 0 ; ii < nAgents ; ii++)
    {
      pp->agent = ii ;
      wego_go (wiggleExportAgent, pp, PP) ; 
    }

  return ;
}

/**************************************************************/

GeneCounts saWiggleExport (PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  GeneCounts gcs = {0} ;
  char tBuf[25] ;
  
  int k = 0, n = 0, wMax = pp->wiggles ? arrayMax (pp->wiggles) : arrayMax (pp->scratches) ;

  if (pp->wiggles)
    {
      for (int nw = 0 ; nw < wMax ; nw++)
	{
	  Array wig = arr (pp->wiggles, nw, Array) ;
	  if (wig)
	    n++ ;
	}
    }
  else
    {
      for (int nw = 0 ; nw < wMax ; nw++)
	{
	  SCR scr = arr (pp->scratches, nw, SCR) ;
	  if (scr)
	    n++ ;
	}
    }
  fprintf (stderr, "%s: start exportation of  %d wiggles\n", timeBufShowNow (tBuf), n) ;
  /* load the channel to start execution */ 

  k = n = 0 ;
  for (int nw = 0 ; nw < wMax ; nw += 2)
    {
      if (
	  (pp->wiggles && (arr (pp->wiggles, nw, Array) ||arr (pp->wiggles, nw+1, Array))) ||
	  (pp->scratches && (arr (pp->scratches, nw, SCR) || arr (pp->scratches, nw+1, SCR)))
	  )
	{
	  if (pp->geneCounts)
	    { /* genes of the forward and of the reverse strand */
	      array (pp->geneCounts, nw, BigArray) = bigArrayHandleCreate (2048, long int, h) ;
	      array (pp->geneCounts, nw + 1, BigArray) = bigArrayHandleCreate (2048, long int, h) ;
	    }
	  channelPut (pp->wwChan, &nw, int) ;
	}
    }
  channelClose (pp->wwChan) ;

  /* synchronize */
  while (channelGet (pp->wwDoneChan, &k, int))
    n++ ;

  fprintf (stderr, "%s: stop wiggle export\n", timeBufShowNow (tBuf)) ;

  if (pp->geneBoxes)
    gcs = wiggleExportGeneCounts (pp) ;

  wiggleExportWiggleStats (pp) ;
  
  ac_free (h) ;
  return gcs ;
}

/**************************************************************/
/**************************************************************/
/**************************************************************/
 
