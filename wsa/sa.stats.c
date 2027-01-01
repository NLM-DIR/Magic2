/*
 * sa.stats.c

 * This module is part of the sortalign package
 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH
 * Created April 18, 2025

 * This is public.


 * This module registers and exports detailled run statistics in tsf format
 */

#include "sa.h"

/**************************************************************/

void saCpuStatRegister (const char *nam, int agent, Array cpuStats, clock_t t1, clock_t t2, long int n)
{
  int s = arrayMax (cpuStats) ;
  CpuSTAT *bs = arrayp (cpuStats, s, CpuSTAT) ;
  bs->nB++ ;
  strncpy (bs->nam, nam, 30) ;
  bs->agent = agent ;
  bs->n += n ;
  bs->tA += t2 - t1 ;  /* active time */
  return ;
} /* saCpuStatRegister */

/**************************************************************/

void saCpuStatCumulate (Array aa, Array a)
{
  int i = arrayMax (aa) ;
  int j = arrayMax (a) ;
  for (int k = 0 ; k < j ; k++)
    array (aa, i + k, CpuSTAT) = array (a, k, CpuSTAT) ;
  return ;
} /* saCpuStatCumulate */

/**************************************************************/

static int cpuStatsOrder (const void *va, const void *vb)
{
  const CpuSTAT *up = va, *vp = vb ;
  int n = 0 ;

  n = strcmp (up->nam, vp->nam) ; if (n) return n ;
  n = up->agent - vp->agent ; if (n) return n ; 
  return 0 ;
} /* cpuStatsOrder */

/**************************************************************/

void saCpuStatExport (const PP *pp, Array stats)
{
  int i, j, iMax = arrayMax (stats) ;
  CpuSTAT *bt, *bs = arrayp (stats, 0, CpuSTAT) ;

  arraySort (stats, cpuStatsOrder) ;
  printf ("\n# Action\tAgent\tnB\tn\ttime (s)") ;
  if (1)
    {  /* details per agent, only useful for debugging and optimizing */
      for (i = 0 ; i < iMax ; i++, bs++)
	{
	  if (! bs->nB)
	    continue ;
	  for (j = i + 1, bt = bs + 1 ; j < iMax ; j++, bt++)
	    {
	      if (strcmp (bs->nam, bt->nam) || bs->agent != bt->agent)
		break ;
	      bs->nB += bt->nB ; bs->n += bt->n, bs->tA += bt->tA ; bt->nB = 0 ;
	    }
	  printf ("\n%s\t%d\t%d\t%ld\t%.0f", bs->nam, bs->agent, bs->nB, bs->n, bs->tA * 1.0 / CLOCKS_PER_SEC) ;
	}
      printf ("\n") ;
    }
  bs = arrayp (stats, 0, CpuSTAT) ;
  for (i = 0 ; i < iMax ; i++, bs++)
    {
      if (! bs->nB)
	continue ;
      for (j = i + 1, bt = bs + 1 ; j < iMax ; j++, bt++)
	{
	  if (strcmp (bs->nam, bt->nam))
	    break ;
	  if (bt->nB)
	    { bs->nB += bt->nB ; bs->n += bt->n, bs->tA += bt->tA ; bt->nB = 0 ; }
	}
      printf ("\n%s\t%d\t%d\t%ld\t%.0f", bs->nam, bs->agent, bs->nB, bs->n, bs->tA  * 1.0 / CLOCKS_PER_SEC) ;
    }
  printf ("\n") ;
  return ;
} /* saCpuStatExport */

/*************************************************************************************/

static int confirmedIntronsCountSites (const PP *pp, int run)
{
  RunSTAT *rc = arrp (pp->runStats, run, RunSTAT) ;
  int nn = 0, ii, iMax = rc->confirmedIntrons ? arrayMax (rc->confirmedIntrons) : 0 ;
  INTRON *zp = iMax ? arrp (rc->confirmedIntrons, 0, INTRON) : 0 ;
  const char *feet = "GT_AG" ;
  const char *feet2 = "GC_AG" ;

  if (run)
    {
      for (ii = 0 ; ii < iMax ; ii++, zp++)
	if (zp->run == run)
	  {
	    int min = 3 ;
	    if (! zp->feet[0])
	      continue ;
	    else if (!strcasecmp (zp->feet, feet))
	      min = 1 ;
	    else if (!strcasecmp (zp->feet, feet2))
	      min = 2 ;
	    if (zp->n + zp->nR >= min)
	      nn++ ;
	  }
    }
  else
    {
      int n = 0, chrom = 0, a1 = 0, a2 = 0, min = 3 ;
      for (ii = 0 ; ii < iMax ; ii++, zp++)
	{
	  if (! zp->feet[0])
	    continue ;
	  if (zp->chrom != chrom || zp->a1 != a1 || zp->a2 != a2)
	    {
	      if (n >= min)
		nn++ ;
	      min = 3 ;
	      if (!strcasecmp (zp->feet, "gt_ag"))
		min = 1 ;
	      else if (!strcasecmp (zp->feet, "gc_ag"))
		min = 2 ;
	      chrom = zp->chrom ; a1 = zp->a1 ; a2 = zp->a2 ;
	      n = 0 ;
	    }
	  n += zp->n + zp->nR ;
	}
      if (n >= min)
	nn++ ;
    }

  return nn ;
} /* confirmedIntronsCountSites */

/*************************************************************************************/

static int confirmedPolyAsCountSites (const PP *pp, int run)
{
  RunSTAT *rc = arrp (pp->runStats, run, RunSTAT) ;
  int nn = 0, ii, iMax = rc->confirmedPolyAs ? arrayMax (rc->confirmedPolyAs) : 0 ;
  POLYA *zp = iMax ? arrp (rc->confirmedPolyAs, 0, POLYA) : 0 ;

  if (run)
    {
      for (ii = 0 ; ii < iMax ; ii++, zp++)
	if (zp->run == run)
	  if (zp->n >= 3)
	    nn++ ;
    }
  else
    {
      int n = 0, chrom = 0, a1 = 0 ;
      for (ii = 0 ; ii < iMax ; ii++, zp++)
	{
	  if (zp->chrom != chrom || zp->a1 != a1)
	    {
	      if (n >= 3)
		nn++ ;
	      chrom = zp->chrom ; a1 = zp->a1 ; n = 0 ;
	    }
	  n += zp->n ;
	}
      if (n >= 3)
	nn++ ;
    }
  return nn ;
} /* confirmedPolyAsCountSites */

/*************************************************************************************/
/*************************************************************************************/

void s2gSamStatsExports (const PP *pp, Array runStats)
{
  AC_HANDLE h = ac_new_handle () ;
  const char *METHOD = pp->method ? pp->method : "01_SortAlign" ;
  Array aa = runStats ;
  RunSTAT *s0 = arrayp (aa, 0, RunSTAT) ;
  RunSTAT *s1 = arrayp (aa, 1, RunSTAT) ;
  ACEOUT ao = aceOutCreate (pp->outFileName, "s2g.samStats", 0, h) ;	
  const char *run = pp->runName ? pp->runName : (dictMax (pp->runDict) == 1 ? dictName (pp->runDict, 1) : "AllRuns") ;
  
  long int nRawReads = pp->nRawReads ? pp->nRawReads : s0->p.nReads ;
  long int nRawBases = pp->nRawBases ? pp->nRawBases : s0->p.nBase1 + s0->p.nBase2 ;
  // long int nClippedRawBases = s0->p.nClippedBase1 + s0->p.nClippedBase2 ;

  aceOutDate (ao, "###", "This file is for debugging, see $run.runStats.tsf for more detailled results\n") ;
  aceOutf (ao, "%s\t%s\tPairs\t%ld\n", run, METHOD, s0->p.nPairs) ;
  aceOutf (ao, "%s\t%s\tAligned_pairs\t%ld\t%.2f%%\tof_raw_pairs\n", run, METHOD, s0->nPairsAligned, (100.0 * s0->nPairsAligned)/(nRawReads/2 + .000001)) ;
  
  aceOutf (ao, "%s\t%s\tnCompatible_pairs\t%ld\t%.2f%%\tof_aligned_pairs\n", run, METHOD, s0->nCompatiblePairs, (100.0 * s0->nCompatiblePairs)/(s0->nPairsAligned + .000001)) ;
  aceOutf (ao, "%s\t%s\tnCircle_pairs\t%ld\t%.2f%%\tof_aligned_pairs\n", run, METHOD, s0->nCirclePairs, (100.0 * s0->nCirclePairs)/(s0->nPairsAligned + .000001)) ;
  aceOutf (ao, "%s\t%s\tNon_compatible_pairs\t%ld\t%.2f%%\tof_aligned_pairs\n", run, METHOD, s0->nIncompatiblePairs, (100.0 * s0->nIncompatiblePairs)/(s0->nPairsAligned + .000001)) ;
  

  aceOutf (ao, "%s\t%s\tReads\t%ld\n", run, METHOD, s0->p.nReads) ;  
  aceOutf (ao, "\n%s\t%s\tRawReads\t%ld\n", run, METHOD, nRawReads) ;
  if (s0->nClippedPolyA) aceOutf (ao, "\n%s\t%s\tClipped_PolyA\t%ld\n", run, METHOD, s0->nClippedPolyA) ;
  if (s0->nClippedPolyT) aceOutf (ao, "\n%s\t%s\tClipped_PolyT\t%ld\n", run, METHOD, s0->nClippedPolyT) ;
  if (s0->nClippedSL) aceOutf (ao, "\n%s\t%s\tClipped_SL\t%ld\n", run, METHOD, s0->nClippedSL) ;
  int nClipped = s0->p.nClippedAdaptor1L + s0->p.nClippedAdaptor2L + s0->p.nClippedAdaptor1R + s0->p.nClippedAdaptor2R ;
  if (nClipped) aceOutf (ao, "\n%s\t%s\tClipped_Adaptors\t%ld\n", run, METHOD, nClipped) ;
  aceOutf (ao, "%s\t%s\tPerfect_reads\t%ld\t%.2f%%\tof_raw_reads\n", run, METHOD, s0->nPerfectReads, (100.0 * s0->nPerfectReads)/(s0->p.nReads + .000001)) ;
  aceOutf (ao, "%s\t%s\tAlignedReads\t%ld\t%.2f%%\tof_raw_reads\n", run, METHOD, s0->nMultiAligned[0], (100.0 * s0->nMultiAligned[0])/(nRawReads + .000001)) ;

  aceOutf (ao, "\n%s\t%s\tnBases\t%ld\n", run, METHOD, s0->p.nBase1 + s0->p.nBase2) ;
  aceOutf (ao, "%s\t%s\tRawBases\t%ld\n", run, METHOD, nRawBases) ;
  aceOutf (ao, "%s\t%s\tnAlignedBases\t%ld\t%.2f%%\tof_raw_bases\n"
	   , run, METHOD
	   , s0->nBaseAligned1 + s0->nBaseAligned2
	   , 100.0 * (s0->nBaseAligned1 + s0->nBaseAligned2) / (nRawBases + .000001)
	   ) ;
  aceOutf (ao, "%s\t%s\tWiggleCumul\t%ld\n", run, METHOD, pp->wiggleCumul) ;
  aceOutf (ao, "%s\t%s\tnErrorEvents\t%ld\t", run, METHOD, s0->nErr) ;
  aceOutPercent (ao, 100.0 * s0->nErr /(.0001 + s0->nBaseAligned1 + s0->nBaseAligned2)) ;
  aceOut (ao, "%\tof_aligned_bases\n") ;
  aceOutf (ao, "%s\t%s\tnMismatches_and_InDels\t%ld\t", run, METHOD, s0->nMID) ;
  aceOutPercent (ao, 100.0 * s0->nMID /(.0001 + s0->nBaseAligned1 + s0->nBaseAligned2)) ;
  aceOut (ao, "%\tof_aligned_bases\n") ;

  aceOutf (ao, "\n%s\t%s\tnPolyA_sites\t%ld\n", run, METHOD, confirmedPolyAsCountSites (pp, 1)) ;

  RUNPAR rp ;
  saRunParGet (1, &rp) ;
  int isRna = rp.isRna ;
  if (1 || isRna > 0)
    {
      aceOutf (ao, "\n%s\t%s\tSupported_introns\t%ld\tgt_ag seen once or other seen 3\n"
	       , run, METHOD, confirmedIntronsCountSites (pp, 1)
	       ) ;
      aceOutf (ao, "\n%s\t%s\tnDoubleIntrons\t%ld\n", run, METHOD, s1->doubleIntrons ? arrayMax (s1->doubleIntrons) : 0) ;
      aceOutf (ao, "%s\t%s\tIntron_supports\t%ld\t%ld\t%ld\t%.3f%%\tpositive_strand_supports\n"
	       , run, METHOD
	       , s0->gt_ag_Support + s0->ct_ac_Support 
	       , s0->gt_ag_Support
	       , s0->ct_ac_Support
	       , pp->runStranding[1]
	       ) ;
    }
  
  long int nUnaligned = nRawReads - s0->nMultiAligned[0] ;
  aceOutf (ao, "\n%s\t%s\tnAlignments\t%ld\t%.2f\tper_aligned_read\n", run, METHOD, s0->nAlignments, (1.0 * s0->nAlignments)/(s0->nMultiAligned[0] + .000001)) ;

  for (int j = 0 ; j < 1 ; j++)
    if (s0->nMultiAligned[j])
      {
	aceOutf (ao, "%s\t%s\tnUnaligned\t%ld\t%.2f%%\tof_raw_reads\n", run, METHOD
		 , nUnaligned
		 , 100.0 * nUnaligned / (nRawReads + .000001)
		 ) ;
      }
  for (int j = 1 ; j < 2 ; j++)
    if (s0->nMultiAligned[j])
      {
	aceOutf (ao, "%s\t%s\tnAlignedOnce\t%ld\t%.2f%%\tof_aligned_reads\n", run, METHOD
		 , s0->nMultiAligned[j]
		 , 100.0 * s0->nMultiAligned[j] / (s0->nMultiAligned[0] + .000001)
		 ) ;
      }
  for (int j = 2 ; j < 11 ; j++)
    if (s0->nMultiAligned[j])
      {
	aceOutf (ao, "%s\t%s\tnMultiAli %d times\t%ld\t%.2f%%\tof_aligned_reads\n", run, METHOD
		 , j, s0->nMultiAligned[j]
		 , 100.0 * s0->nMultiAligned[j] / (s0->nMultiAligned[0] + .000001)
		 ) ;
      }
  aceOutf (ao, "%s\t%s\tnAlignedSeveralTimes\t%ld\t%.2f%%\tof_raw_reads\n", run, METHOD, s0->nMultiAligned[0] - s0->nMultiAligned[1], (100.0 * (s0->nMultiAligned[0] - s0->nMultiAligned[1]))/(nRawReads + .000001)) ;

  long int verif = nUnaligned ;
  for (int j = 1 ; j < 11 ; j++)
    verif += s0->nMultiAligned[j] ;
  aceOutf (ao, "nReads = %ld , sum of multiAli = %ld, verif = %ld\n", nRawReads, verif, nRawReads - verif) ; 

  ac_free (h) ;
  return ;
} /* s2gSamStatsExport */

/**************************************************************/
/**************************************************************/
/* cumulate int global runStats the content of bb->runStats */
void saRunStatsCumulate (int run, PP *pp, BB *bb)
{
  Array aa = pp->runStats ;
  RunSTAT *up = arrayp (aa, run, RunSTAT) ;
  RunSTAT *vp = &(bb->runStat) ;
			    
  up->p.run = run ;
  up->p.nPairs += vp->p.nPairs ;

  up->nCompatiblePairs += vp->nCompatiblePairs ;
  up->nIncompatiblePairs += vp->nIncompatiblePairs ;
  up->nCirclePairs += vp->nCirclePairs ;
  up->nOrphans += vp->nOrphans ;
  up->n2ChromsPairs += vp->n2ChromsPairs ;
  up->nPairsAligned += vp->nPairsAligned ;

  up->p.nReads += vp->p.nReads ;
  up->p.nBase1 += vp->p.nBase1 ;
  up->p.nBase2 += vp->p.nBase2 ;
  up->p.nClippedBase1 += vp->p.nClippedBase1 ;
  up->p.nClippedBase2 += vp->p.nClippedBase2 ;

  up->p.lowEntropy += vp->p.lowEntropy ;
  up->p.tooShort += vp->p.tooShort ;
  up->p.lowEntropyBases += vp->p.lowEntropyBases ;
  up->p.tooShortBases += vp->p.tooShortBases ;

  up->gt_ag_Support += vp->gt_ag_Support ;
  up->ct_ac_Support += vp->ct_ac_Support ;
  
  for (int i = 0 ; i < 5 ; i++)
    up->p.NATGC[i] += vp->p.NATGC[i] ;
  for (int i = 0 ; i < 5 ; i++)
    up->p.aligned_NATGC[i] += vp->p.aligned_NATGC[i] ;
  for (int i = 0 ; i < 5 * LETTERMAX; i++)
    up->p.letterProfile1[i] += vp->p.letterProfile1[i] ;
  for (int i = 0 ; i < 5 * LETTERMAX; i++)
    up->p.letterProfile2[i] += vp->p.letterProfile2[i] ;
  for (int i = 0 ; i < 5 * LETTERMAX; i++)
    up->p.clippedLetterProfile1[i] += vp->p.clippedLetterProfile1[i] ;
  for (int i = 0 ; i < 5 * LETTERMAX; i++)
    up->p.clippedLetterProfile2[i] += vp->p.clippedLetterProfile2[i] ;
  for (int i = 0 ; i < 5 * LETTERMAX; i++)
    up->p.aligned_letterProfile1[i] += vp->p.aligned_letterProfile1[i] ;
  for (int i = 0 ; i < 5 * LETTERMAX; i++)
    up->p.aligned_letterProfile2[i] += vp->p.aligned_letterProfile2[i] ;
  for (int i = 0 ; i < 11 ; i++)
    up->nMultiAligned[i] += vp->nMultiAligned[i] ;
  for (int i = 0 ; i < 256 ; i++)
    up->nBasesAlignedPerTargetClass[i] += vp->nBasesAlignedPerTargetClass[i] ;

  for (int i = 0 ; i < OVERHANGMAX ; i++)
    up->overhangL1[i] += vp->overhangL1[i] ;
  for (int i = 0 ; i < OVERHANGMAX ; i++)
    up->overhangL2[i] += vp->overhangL2[i] ;

  for (int i = 0 ; i < OVERHANGMAX ; i++)
    up->overhangR1[i] += vp->overhangR1[i] ;
  for (int i = 0 ; i < OVERHANGMAX ; i++)
    up->overhangR2[i] += vp->overhangR2[i] ;

  up->nPerfectReads += vp->nPerfectReads ;
  up->nAlignments += vp->nAlignments ;
  up->nComplexReads += vp->nComplexReads ;
  up->nPartialReads += vp->nPartialReads ;
  up->nBaseAligned1 += vp->nBaseAligned1 ;
  up->nBaseAligned2 += vp->nBaseAligned2 ;
  if (up->p.minReadLength == 0 || up->p.minReadLength > vp->p.minReadLength)
    up->p.minReadLength = vp->p.minReadLength ;
  if (up->p.maxReadLength < vp->p.maxReadLength)
    up->p.maxReadLength = vp->p.maxReadLength ;
  up->nErr += vp->nErr ;
  up->nMID += vp->nMID ;
  
  up->nClippedPolyA += vp->nClippedPolyA ;
  up->nClippedPolyT += vp->nClippedPolyT ;
  for (int i = 0 ; i < SLMAX ; i++)
    up->nClippedSls[i] += vp->nClippedSls[i] ;

  up->p.nClippedAdaptor1L += vp->p.nClippedAdaptor1L ;
  up->p.nClippedAdaptor1R += vp->p.nClippedAdaptor1R ;
  up->p.nClippedAdaptor2L += vp->p.nClippedAdaptor2L ;
  up->p.nClippedAdaptor2R += vp->p.nClippedAdaptor2R ;
  
  if (vp->errors)
    for (int i = 0 ; i < arrayMax (vp->errors) ; i++)
      array (up->errors, i, int) += array (vp->errors, i, int) ;
  for (int i = 0 ; i < 256 ; i++)
    {
      up->RF[i] += vp->RF[i] ;
      up->RR[i] += vp->RR[i] ;
      up->BF[i] += vp->BF[i] ;
      up->BR[i] += vp->BR[i] ;
    }
  if (!up->p.lengthDistribution)
    {
      up->p.lengthDistribution = arrayHandleCopy (vp->p.lengthDistribution, pp->h) ;
    }
  else
    {
      for (int i = 0 ; i < arrayMax (vp->p.lengthDistribution) ; i++)
	array (up->p.lengthDistribution, i , long int) += array (vp->p.lengthDistribution, i , long int) ;
    }
  if (!up->p.clippedLengthDistribution)
    {
      up->p.clippedLengthDistribution = arrayHandleCopy (vp->p.clippedLengthDistribution, pp->h) ;
    }
  else
    {
      for (int i = 0 ; i < arrayMax (vp->p.clippedLengthDistribution) ; i++)
	array (up->p.clippedLengthDistribution, i , long int) += array (vp->p.clippedLengthDistribution, i , long int) ;
    }
  if (!up->alignedLengthDistribution)
    {
      up->alignedLengthDistribution = arrayHandleCopy (vp->alignedLengthDistribution, pp->h) ;
    }
  else
    {
      for (int i = 0 ; i < arrayMax (vp->alignedLengthDistribution) ; i++)
	array (up->alignedLengthDistribution, i , long int) += array (vp->alignedLengthDistribution, i , long int) ;
    }
  if (!up->insertLengthDistribution)
    {
      up->insertLengthDistribution = arrayHandleCopy (vp->insertLengthDistribution, pp->h) ;
    }
  else
    {
      for (int i = 0 ; i < arrayMax (vp->insertLengthDistribution) ; i++)
	array (up->insertLengthDistribution, i , long int) += array (vp->insertLengthDistribution, i , long int) ;
    }
  return ;
} /* saRunStatsCumulate */
 
/**************************************************************/

static void saLetterProfileExport (const PP *pp, int run, RunSTAT *up, BOOL clipped)
{
  AC_HANDLE h = ac_new_handle () ;
  const char *runName = dictName (pp->runDict, run) ;
  char *title = hprintf (h, "%s.%setterProfile.tsf", runName, clipped ? "clippedL" : "l") ;
  ACEOUT ao = aceOutCreate (pp->outFileName, title, 0, h) ;
  aceOutDate (ao, "##", hprintf (h, "Run %s Letter Profile (before alignment) limited to %d letters", runName, clipped ? "Clipped" : "Raw", LETTERMAX)) ;
  long int nn ;
  long int *aa = clipped ? up->p.clippedLetterProfile1 : up->p.letterProfile1 ;
  int i, j ;

  for (j = 0, nn = 0 ; j < 5 ; j++)
    nn += aa[j] ;
  if (nn)
    {
      aceOutf (ao, "# Run.f\tPosition\tiiiiiifffff\tAny\tN\tA\tT\tG\tC\t%%N\t%%A\t%%T\t%%G\t%%C\n") ;
      for (i = 0 ; i < LETTERMAX ; i++)
	{
	  int i5 = 5 * i ;
	  for (j = 0, nn = 0 ; j < 5 ; j++)
	    nn += aa[i5 + j] ;
	  if (! nn)
	    break ;
	  aceOutf (ao, "%s.f\t%d\tiiiiiifffff\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f\n"
		   , runName
		   , i + 1, nn, aa[i5 + 0], aa[i5 + 1], aa[i5 + 2], aa[i5 + 3], aa[i5 + 4]
		   , 100.0 * aa[i5 + 0]/nn, 100.0 * aa[i5 + 1]/nn, 100.0 * aa[i5 + 2]/nn, 100.0 * aa[i5 + 3]/nn, 100.0 * aa[i5 + 4]/nn
		   ) ;
	}
    }

  aa = clipped ? up->p.clippedLetterProfile2 : up->p.letterProfile2 ;
  for (j = 0, nn = 0 ; j < 5 ; j++)
    nn += aa[j] ;
  if (nn)
    {
      aceOutf (ao, "# Run.r\tPosition\tiiiiiifffff\tAny\tN\tA\tT\tG\tC\t%%N\t%%A\t%%T\t%%G\t%%C\n") ;
      for (i = 0 ; i < LETTERMAX ; i++)
	{
	  int i5 = 5 * i ;
	  for (j = 0, nn = 0 ; j < 5 ; j++)
	    nn += aa[i5 + j] ;
	  if (! nn)
	    break ;
	  aceOutf (ao, "%s.r\t%d\tiiiiiifffff\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f\n"
		   , runName
		   , i + 1, nn, aa[i5 + 0], aa[i5 + 1], aa[i5 + 2], aa[i5 + 3], aa[i5 + 4]
		   , 100.0 * aa[i5 + 0]/nn, 100.0 * aa[i5 + 1]/nn, 100.0 * aa[i5 + 2]/nn, 100.0 * aa[i5 + 3]/nn, 100.0 * aa[i5 + 4]/nn
		   ) ;
	}
    }

  aceOutf (ao, "\n\n") ;
  ac_free (h) ;
  return ;
} /* saLetterProfileExport */
 
/**************************************************************/

static BOOL readOneAdaptor (unsigned char adaptor[32], RunSTAT *up, BOOL isLeft, int pass, int *bestp, BOOL coded)
{
  int best = 0, best2, i, j, di, nn, nL = 0, good = 0 ;
  
  long int *aa = isLeft ? (pass ? up->overhangL2 : up->overhangL1) : (pass ? up->overhangR2 : up->overhangR1) ;
  /* find the best first letter */
  for (best = i = j = nn = 0 ; i < 4 ; i++)
    {
      int n = aa[150 * i + i] ;
      if (n > nn) { best = i ; nn = n ; }
    }
  /* cumulate in best the shifted histogram of the second letter of the best case */
  best2 = best ;
  di = 0 ;
  while (best2 == best && ++di < 6)
    {
      for (best2 = j = nn = 0 ; j < 5 ; j++)
	{
	  int n = aa[150 * best + 5 *di + j] ;
	  if (n > nn) { best2 = j ; nn = n ; }
	}
    }
  if (1) 
    { /* clean deconvoluted image */
      if (best2 != best)
	{ 
	  for (i = di ; i < 30 ; i++)
	    for (j = 0 ; j < 5 ; j++)
	      aa[150 * best + 5 * i + j] += aa[150 * best2 + 5 * (i-di) + j] ;
	  for (i = 0 ; i < di ; i++)
	    aa[150 * best + best + 5 *i] += aa[150 * best2 + best2] ;
	}
    }
  else
    {   /* standard blurred image, to present in the problem */
      di = 0 ;
      for (best2 =0 ; best2 < 4 ; best2++)
	if (best2 != best)
	  { 
	    for (i = di ; i < 30 ; i++)
	      for (j = 0 ; j < 5 ; j++)
		aa[150 * best + 5 * i + j] += aa[150 * best2 + 5 * (i-di) + j] ;
	    for (i = 0 ; i < di ; i++)
	      aa[150 * best + best + 5 *i] += aa[150 * best2 + best2] ;
	  }
    }
  if (1)
    {
      char *atgc = "ATGC" ;
      char ATGC[4] = {A_, T_, G_, C_} ;
      memset (adaptor, coded ? N_ : 'n' , 30) ; adaptor[30] = 0 ;
      
      for (i = 0 ; i < 30 ; i++)
	{
	  int i5 = best * 150 + i * 5 ;
	  for (j = 0, nn = 0 ; j < 5 ; j++)
	    nn += aa[i5 + j] ;
	  for (j = 0 ; j < 4 ; j++)
	    if (100 * aa[i5 + j] > 52 * nn && nn > 256)
	      {
		if (j > 0) good++ ;
		nL += nn ;
		adaptor[i] = coded ? ATGC[j] : atgc[j] ;
	      }
	}
    }
  adaptor[31] = 0 ;
  if (bestp) *bestp = best ;
  if (good < 8 || nL < 20000)
    { memset (adaptor, 0, 30) ; good = 0 ; }
  return good >= 8 ? TRUE : FALSE ;
}

/**************************************************************/
/* read the adaptors for the frequency histogram of the overhangs */
BOOL saReadAdaptors (ADAPTORS *adaptors, RunSTAT *up, BOOL coded)
{
  BOOL ok = FALSE ;
  
  memset (adaptors, 0, sizeof(ADAPTORS)) ;
  ok |= readOneAdaptor (adaptors->a1L, up, TRUE, 0, 0, coded) ;
  ok |= readOneAdaptor (adaptors->a1R, up, FALSE, 0, 0, coded) ;
  if (up->p.nPairs)
    {
      ok |= readOneAdaptor (adaptors->a2L, up, TRUE, 1, 0, coded) ;
      ok |= readOneAdaptor (adaptors->a2R, up, FALSE, 1, 0, coded) ;
    }
  return ok ;
} /* saReadAdaptors */

/**************************************************************/

/* read1 then read2 */
static void saOverhangExport (const PP *pp, int run, RunSTAT *up, BOOL isLeft)
{
  AC_HANDLE h = ac_new_handle () ;
  const char *runName = dictName (pp->runDict, run) ;
  char *title = hprintf (h, "%s.overhang.%s.tsf", runName, isLeft ? "5prime" : "3prime") ;
  long int nn = 0 ;
  long int *aa = 0 ;
  int i, j ;
  ACEOUT ao = aceOutCreate (pp->outFileName, title, 0, h) ;
  int best = 0 ;
  int pass, passMax = up->p.nPairs ? 2 : 1 ; 
  char *suffix ;
  unsigned char adaptor[32] = {0} ;
  
  for (pass = 0 ; pass < passMax ; pass++)
    {
      suffix = passMax == 1 ? "" : (pass == 0 ? "_R1" : "_R2") ;
      if (pass == 1) aceOutf (ao, "\n\n\n\n\n\n") ;
      aa = isLeft ? (pass ? up->overhangL2 : up->overhangL1) : (pass ? up->overhangR2 : up->overhangR1) ;
      aceOutDate (ao, "##", hprintf (h, "Run %s reverse complement of the %d prime unaligned overhang  profile limited to 32 letters", runName, isLeft ? 5 : 3)) ;

      best = 0 ;
      readOneAdaptor (adaptor, up, isLeft, pass, &best, FALSE) ;
      aceOutf (ao, "## Adaptor%s %s\n", suffix, adaptor) ;
      
      aceOutf (ao, "# Run.f\tPosition\tiiiiiifffff\tAny\tA\tT\tG\tC\tN\t%%A\t%%T\t%%G\t%%C\t%%N\n") ;
      for (i = 0 ; i < 30 ; i++)
	{
	  int i5 = best * 150 + i * 5 ;
	  for (j = 0, nn = 0 ; j < 5 ; j++)
	    nn += aa[i5 + j] ;
	  if (nn >= 100)
	    aceOutf (ao, "%s%s\t%d\tiiiiiifffff\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f\n"
		     , runName, suffix
		     , i + 1, nn, aa[i5 + 0], aa[i5 + 1], aa[i5 + 2], aa[i5 + 3], aa[i5 + 4]
		     , 100.0 * aa[i5 + 0]/nn, 100.0 * aa[i5 + 1]/nn, 100.0 * aa[i5 + 2]/nn, 100.0 * aa[i5 + 3]/nn, 100.0 * aa[i5 + 4]/nn
			 ) ;
	  else
	    aceOutf (ao, "%s%s\t%d\tiiiiii\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\n"
		     , runName, suffix
		     , i + 1, nn, aa[i5 + 0], aa[i5 + 1], aa[i5 + 2], aa[i5 + 3], aa[i5 + 4]
		     ) ;
	  
	    }
    }
  
  aceOutf (ao, "\n\n") ;
  ac_free (h) ;
  return ;
} /* saOverhangExport */
  
/**************************************************************/
  
void saRunStatExport (const PP *pp, int run, GeneCounts gcs)
{
  const char *rNam = dictName (pp->runDict, run) ;
  AC_HANDLE h = ac_new_handle () ;
  char *fNam = hprintf (h, "%s%s.runStats.tsf"
			, pp->outFileName
			, rNam
			) ;
  ACEOUT ao = aceOutCreate (fNam, 0, 0,  h) ;
      
  long int LD[7] ;

  memset (LD, 0, sizeof (LD)) ;
  
  RUNPAR rp0 ;
  saRunParGet (run, &rp0) ;
  aceOutDate (ao, "##", hprintf (h, "Run statistics on index %s, seed length %d, max repeats %d, error cost %d", pp->indexName, pp->seedLength, pp->maxTargetRepeats, rp0.errCost)) ;
  if (run)
    {
      RunSTAT *up = arrp (pp->runStats, run, RunSTAT) ;
      saLetterProfileExport (pp, run, up, TRUE) ;
      saLetterProfileExport (pp, run, up, FALSE) ;
      saOverhangExport (pp, run, up, TRUE) ;
      saOverhangExport (pp, run, up, FALSE) ;      
      if (up->p.nReads)
	{
	  const char *runNam = dictName (pp->runDict, run) ;
	  
	  aceOutf (ao, "%s\tPairs\ti\t%ld\n", runNam, up->p.nPairs) ;
	  aceOutf (ao, "%s\tAligned_pairs\tift\t%ld\t%.3f\tof_raw_pairs\n"
		   , runNam
		   , up->nPairsAligned
		   , 100.0 * up->nPairsAligned / (.000001 + up->p.nPairs)
		   ) ;
	  aceOutf (ao, "%s\tCompatible_pairs\tift\t%ld\t%.3f\tof_aligned_pairs\n"
		   , runNam
		   , up->nCompatiblePairs
		   , 100.0 * up->nCompatiblePairs / (.000001 + up->nPairsAligned)
		   ) ;
	  aceOutf (ao, "%s\tCircle_pairs\tift\t%ld\t%.3f\tof_aligned_pairs\n"
		   , runNam
		   , up->nCirclePairs
		   , 100.0 * up->nCirclePairs / (.000001 + up->nPairsAligned)
		   ) ;
	  aceOutf (ao, "%s\tNon_compatible_pairs\tift\t%ld\t%.3f\tof_aligned_pairs\n"
		   , runNam
		   , up->nIncompatiblePairs
		   , 100.0 * up->nIncompatiblePairs / (.000001 + up->nPairsAligned)
		   ) ;
	  aceOutf (ao, "%s\tReads\ti\t%ld\n", runNam, up->p.nReads) ;

	  if (up->p.tooShort) aceOutf (ao, "%s\tToo_short_reads\ti\t%ld\n", runNam, up->p.tooShort) ;
	  if (up->p.lowEntropy)  aceOutf (ao, "%s\tLow_entropy_reads\ti\t%ld\n", runNam, up->p.lowEntropy) ;
	  if (up->p.tooShortBases) aceOutf (ao, "%s\tToo_short_bases\ti\t%ld\n", runNam, up->p.tooShortBases) ;
	  if (up->p.lowEntropyBases)  aceOutf (ao, "%s\tLow_entropy_bases\ti\t%ld\n", runNam, up->p.lowEntropyBases) ;
	  aceOutf (ao, "%s\tAligned_reads\tift\t%ld\t%.3f\tof_raw_reads\t%.3f\tof_good_reads\n"
		   , runNam
		   , up->nMultiAligned[0]
		   , 100.0 * up->nMultiAligned[0] / (.000001 + up->p.nReads)
		   , 100.0 * up->nMultiAligned[0] / (.000001 + up->p.nReads - up->p.tooShort - up->p.lowEntropy)
		   ) ;
	  aceOutf (ao, "%s\tUnligned_reads\tift\t%ld\t%.3f\tof_raw_reads\n"
		   , runNam
		   , up->p.nReads - up->nMultiAligned[0]
		   , 100.0 * (up->p.nReads - up->nMultiAligned[0]) / (.000001 + up->p.nReads)
		   ) ;
	  aceOutf (ao, "%s\tPerfect_reads\tift\t%ld\t%.3f\tof_raw_reads\n"
		   , runNam
		   , up->nPerfectReads
		   , 100.0 * up->nPerfectReads / (.000001 + up->p.nReads)
		   ) ;

	  aceOutf (ao, "%s\tComplex_reads\tift\t%ld\t%.3f\tof_aligned_reads\n"
		   , runNam
		   , up->nComplexReads
		   , 100.0 * up->nComplexReads / (.000001 + up->nMultiAligned[0])
		   ) ;

	  aceOutf (ao, "%s\tPartial_reads\tift\t%ld\t%.3f\tof_aligned_reads\n"
		   , runNam
		   , up->nPartialReads
		   , 100.0 * up->nPartialReads / (.000001 + up->nMultiAligned[0])
		   ) ;

	  aceOutf (ao, "%s\tBases\tiii\t%ld\t%ld\t%ld\n"
		   , runNam
		   , up->p.nBase1 + up->p.nBase2
		   , up->p.nBase1
		   , up->p.nBase2
		   ) ;
	  aceOutf (ao, "%s\tClipped_bases\tiii\t%ld\t%ld\t%ld\n"
		   , runNam
		   , up->p.nClippedBase1 + up->p.nClippedBase2
		   , up->p.nClippedBase1
		   , up->p.nClippedBase2
		   ) ;
	  aceOutf (ao, "%s\tAligned_bases\tififift\t%ld\t%.3f\t%ld\t%.3f\t%ld\t%.3f\tof_accepted_clipped_bases\n"
		   , runNam
		   , up->nBaseAligned1 + up->nBaseAligned2
		   , 100.0*(up->nBaseAligned1 + up->nBaseAligned2)/(.0001 + up->p.nClippedBase1 + up->p.nClippedBase2)
		   , up->nBaseAligned1
		   , 100.0 * up->nBaseAligned1/(.000001 + up->p.nClippedBase1)
		   , up->nBaseAligned2
		   , 100.0 * up->nBaseAligned2/(.000001 + up->p.nClippedBase2)
		   ) ;

	  aceOutf (ao, "%s\tUnaligned_bases\ti\t%ld\n"
		   , runNam
		   , up->p.nBase1 + up->p.nBase2 - up->nBaseAligned1 - up->nBaseAligned2
		   ) ;

	  aceOutf (ao, "%s\tUnaligned_clipped_bases\ti\t%ld\n"
		   , runNam
		   , up->p.nClippedBase1 + up->p.nClippedBase2 - up->nBaseAligned1 - up->nBaseAligned2
		   ) ;

	  up->intergenic = up->wiggleCumul - up->cds - up->utr - up->intronic ;
	  aceOutf (ao, "%s\tGenome_length\ti\t%ld\n", runNam, pp->genomeLength) ;
	  if (pp->wiggles)
	    aceOutf (ao, "%s\tCDS_utr_intronic_intergenic_Bases\tifififif\t%ld\t%.3f\t%ld\t%.3f\t%ld\t%.3f\t%ld\t%.3f\n"
		     , runNam
		     , up->cds
		     , 100.0*(up->cds)/(.000001 + up->cds + up->utr + up->intronic + up->intergenic)
		     , up->utr
		     , 100.0*(up->utr)/(.000001 + up->cds + up->utr + up->intronic + up->intergenic)
		     , up->intronic
		     , 100.0*(up->intronic)/(.000001 + up->cds + up->utr + up->intronic + up->intergenic)
		     , up->intergenic
		     , 100.0*(up->intergenic)/(.000001 + up->cds + up->utr + up->intronic + up->intergenic)
		     ) ;

	  aceOutf (ao, "%s\tATGCN\tiiiii\t%ld\t%ld\t%ld\t%ld\t%ld\n"
		   , runNam
		   , up->p.NATGC[1]
		   , up->p.NATGC[2]
		   , up->p.NATGC[3]
		   , up->p.NATGC[4]
		   , up->p.NATGC[0]
		   ) ;

	  aceOutf (ao, "%s\tAligned_ATGCN\tiiiii\t%ld\t%ld\t%ld\t%ld\t%ld\n"
		   , runNam
		   , up->p.aligned_NATGC[1]
		   , up->p.aligned_NATGC[2]
		   , up->p.aligned_NATGC[3]
		   , up->p.aligned_NATGC[4]
		   , up->p.aligned_NATGC[0]
		   ) ;

	  if (1)
	    {
	      ADAPTORS adaptors = {{0}} ;
	      saReadAdaptors (&adaptors, up, FALSE) ;
	      if (1)
		{
		  if (up->p.nClippedAdaptor1L)
		    {
		      unsigned char *cp = adaptors.a1L ;
		      aceOutf (ao, "%s\tClipped_5prime_Adaptor_read1\tit\t%ld\t%s\n"
			       , runNam
			       , up->p.nClippedAdaptor1L
			       , cp ? cp : (unsigned char *)""
			       ) ;
		    }
		  
		  if (up->p.nClippedAdaptor1R)
		    {
		      unsigned char *cp = adaptors.a1R  ;
		      aceOutf (ao, "%s\tClipped_3prime_Adaptor_read1\tit\t%ld\t%s\n"
			       , runNam
			       , up->p.nClippedAdaptor1R
			       , cp ? cp : (unsigned char *)""
			       ) ;
		    }
		  
		  if (up->p.nClippedAdaptor2L)
		    {
		      unsigned char *cp = adaptors.a2L ;
		      aceOutf (ao, "%s\tClipped_5prime_Adaptor_read1\tit\t%ld\t%s\n"
			       , runNam
			       , up->p.nClippedAdaptor2L
			       , cp ? cp : (unsigned char *)""
			       ) ;
		    }
		  
		  if (up->p.nClippedAdaptor2R)
		    {
		      unsigned char *cp = adaptors.a2R ;
		      aceOutf (ao, "%s\tClipped_3prime_Adaptor_read2\tit\t%ld\t%s\n"
			       , runNam
			       , up->p.nClippedAdaptor2R
			       , cp ? cp : (unsigned char *)""
			       ) ;
		    }
		}
	    }

	  for (int i = 1 ; i < SLMAX ; i++)  /* 1 for SL1, see alignFindSL */
	    if (up->nClippedSls[i])
	      {
		char buf[64] = {0} ;
		const char *sl = pp->SLs && i <= arrayMax (pp->SLs) ? arr (pp->SLs, i - 1, char *) : "" ;
		for (int j = 0 ; sl[j] && j < 63 ; j++)
		  buf[j] = ace_upper (dnaDecodeChar[(int)sl[j]]) ;
		aceOutf (ao, "%s\tClipped_SL%d\tit\t%ld\t%s\n"
			 , runNam
			 , i, up->nClippedSls[i], buf
			 ) ;
	      }
	  if (up->nClippedPolyA)
	    aceOutf (ao, "%s\tClipped_polyA\ti\t%ld\n"
		     , runNam
		     , up->nClippedPolyA
		     ) ;
	  if (up->nClippedPolyT)
	    aceOutf (ao, "%s\tClipped_polyT\ti\t%ld\n"
		     , runNam
		     , up->nClippedPolyT
		     ) ;
	  
	  aceOutf (ao, "%s\tpolyA_sites\ti\t%ld\n"
		   , runNam
		   , confirmedPolyAsCountSites (pp, run)
		   ) ;
	  
	  aceOutf (ao, "%s\tWiggleCumul\ti\t%ld\n", runNam, up->wiggleCumul) ;
	  aceOutf (ao, "%s\tStrand_shift\ti\t%d\t%.2f\n", runNam, up->bestShift, up->bestUv) ;
	  aceOutf (ao, "%s\tErrors\tift\t%ld\t"
		   , runNam
		   , up->nErr
		   ) ;
	  aceOutPercent (ao, 100.0 * up->nErr /(.0001 + up->nBaseAligned1 + up->nBaseAligned2)) ;
	  aceOut (ao, "%\tof_aligned_bases\n") ;
	  aceOutf (ao, "%s\tMismatches_and_InDels\tift\t%ld\t"
		   , runNam
		   , up->nMID
		  ) ;
	  aceOutPercent (ao, 100.0 * up->nMID /(.0001 + up->nBaseAligned1 + up->nBaseAligned2)) ;
	  aceOut (ao, "%\tof_aligned_bases.\n") ;
	  
	  RUNPAR rp ;
	  BOOL isSet = saRunParGet (run, &rp) ;
	  int isRna = rp.isRna ;
	  if (isSet)
	    aceOutf (ao, "%s\tStrategy\ti\t%d\n"
		     , runNam
		     , isRna
		     ) ;
	  int nLanes = atomic_fetch_add_explicit (arrp (pp->runLanes, run, atomic_int), 0, memory_order_relaxed) ;
	  aceOutf (ao, "%s\tnLanes\ti\t%d\n"
		   , runNam
		   , nLanes
		   ) ;
	  aceOutf (ao, "%s\tminAli\ti\t%d\n"
		   , runNam
		   , rp.minAli[0]
		   ) ;
	  aceOutf (ao, "%s\tminScore\ti\t%d\n"
		   , runNam
		   , rp.minScore[0]
		   ) ;
	  if (pp->shortLength) /* in a short-read library this is the limit for a 22 bases read, see saShortMinAli */
	    aceOutf (ao, "%s\t%sminAli_on_short_targets\ti\t%d\n"
		     , runNam, rp.shortMode ? "Short_read_library_" : ""
		     , rp.minAli[1]
		     ) ;
	  
	  aceOutf (ao, "%s\tminReadLength\ti\t%d\n"
		   , runNam
		   , rp.shortMode ? rp.minLength : pp->minLength
		   ) ;
	  aceOutf (ao, "%s\tminEntropy\ti\t%d\n"
		   , runNam
		   , saReadMinEntropy (pp, rp.minAli[0], rp.shortMode ? 22 : 100)
		   ) ;
	  aceOutf (ao, "%s\tseedLength\ti\t%d\n"
		   , runNam
		   , pp->seedLength
		   ) ;
	  
	  if (isRna > 0)
	    {
	      aceOutf (ao, "%s\tIntron_supports\titititftitititit\t%ld\tany\t%ld\tgt_ag\t%ld\tct_ac\t%.3f%%\tpositive_strand_supports\t%ld\tKnown_gt_ag\t%ld\tKnown_other\t%ld\tNovel_gt_ag\t%ld\tNovel_other.\n"
		       , runNam
		       , up->gt_ag_Support + up->ct_ac_Support 
		       , up->gt_ag_Support
		       , up->ct_ac_Support 
		       , pp->runStranding[run]
		       , up->nrIntronSupports[3]
		       , up->nrIntronSupports[2]
		       , up->nrIntronSupports[1]
		       , up->nrIntronSupports[0]
		       ) ;
	      aceOutf (ao, "%s\tSupported_introns\tititititit\t%ld\tany\t%ld\tKnown_gt_ag\t%ld\tKnown_other\t%ld\tNovel_gt_ag\t%ld\tNovel_other\n"
		       , runNam
		       , up->nrSupportedIntrons[4]
		       , up->nrSupportedIntrons[3]
		       , up->nrSupportedIntrons[2]
		       , up->nrSupportedIntrons[1]
		       , up->nrSupportedIntrons[0]
		       ) ;
	    }
	  aceOutf (ao, "%s\tMin_read_length\ti\t%d\n", runNam, up->p.minReadLength) ;
	  aceOutf (ao, "%s\tMax_read_length\ti\t%d\n", runNam, up->p.maxReadLength) ;
	  if (up->p.lengthDistribution)
	    {
	      long int j = 0 ;
	      int mode = 0 ;
	      int i, iMax = arrayMax (up->p.lengthDistribution) ;
	      memset (LD, 0, sizeof (LD)) ;
	      if (iMax)
		{
		  long int *xp = arrp (up->p.lengthDistribution, 0, long int) ;
		  for (i = 0 ; i < iMax ; i++, xp++)
		    {
		      j += *xp ;
		      LD[6] += i * (*xp) ;
		      if (*xp > LD[5])
			{ LD[5] = *xp ; mode = i ; }
		    }
		  LD[5] = mode ;
		  LD[6] = j ? LD[6]/j : 0 ; /* average */
		  /* construct the cumulated distrib */  
		  xp = arrp (up->p.lengthDistribution, 0, long int) ;
		  for (xp++, i = 1 ; i < iMax ; i++, xp++)
		    {
		      xp[0] += xp[-1] ;
		      if (! LD[0] && *xp >= j/100) LD[0] = i ;
		      if (! LD[1] && *xp >= 5*j/100) LD[1] = i ;
		      if (! LD[2] && *xp >= 50*j/100) LD[2] = i ;
		      if (! LD[3] && *xp >= 95*j/100) LD[3] = i ;
		      if (! LD[4] && *xp >= 99*j/100) LD[4] = i ;
		    }
		  aceOutf (ao, "%s\tLength_distribution_1_5_50_95_99_mode_av\tiiiiiii", runNam) ;
		  for (i=0;i<7;i++)
		    aceOutf (ao, "\t%ld", LD[i]) ;
		  aceOutf (ao, "\n") ;
		}
	    }
	  if (up->p.clippedLengthDistribution)
	    {
	      long int j = 0 ;
	      int mode = 0 ;
	      int i, iMax = arrayMax (up->p.clippedLengthDistribution) ;

	      if (iMax)
		{
		  char *fNamCL = hprintf (h, "%s%s.clippedLengthHistogram.tsf"
					  , pp->outFileName
					  , rNam
					  ) ;
		  ACEOUT aoCL = aceOutCreate (fNamCL, 0, 0,  h) ;
		  aceOutDate (aoCL, "##", hprintf (h, "Read Length distribution after clipping the 3\' adaptors\n")) ;
		  aceOutf (aoCL, "#run\tLength\tformat\tNumber of reads\n") ;
		  long int *xp = arrp (up->p.clippedLengthDistribution, 0, long int) ;
		  for (i = 0 ; i < iMax ; i++, xp++)
		    aceOutf (aoCL, "%s\t%d\ti\t%u\n", runNam, i, *xp) ;
		}

	      memset (LD, 0, sizeof (LD)) ;
	      if (iMax)
		{
		  long int *xp = arrp (up->p.clippedLengthDistribution, 0, long int) ;
		  for (i = 0 ; i < iMax ; i++, xp++)
		    {
		      j += *xp ;
		      LD[6] += i * (*xp) ;
		      if (*xp > LD[5])
			{ LD[5] = *xp ; mode = i ; }
		    }
		  LD[5] = mode ;
		  LD[6] = j ? LD[6]/j : 0 ; /* average */
		  /* construct the cumulated distrib */  
		  xp = arrp (up->p.clippedLengthDistribution, 0, long int) ;
		  for (xp++, i = 1 ; i < iMax ; i++, xp++)
		    {
		      xp[0] += xp[-1] ;
		      if (! LD[0] && *xp >= j/100) LD[0] = i ;
		      if (! LD[1] && *xp >= 5*j/100) LD[1] = i ;
		      if (! LD[2] && *xp >= 50*j/100) LD[2] = i ;
		      if (! LD[3] && *xp >= 95*j/100) LD[3] = i ;
		      if (! LD[4] && *xp >= 99*j/100) LD[4] = i ;
		    }
		  aceOutf (ao, "%s\tClipped_length_distribution_1_5_50_95_99_mode_av\tiiiiiii", runNam) ;
		  for (i=0;i<7;i++)
		    aceOutf (ao, "\t%ld", LD[i]) ;
		  aceOutf (ao, "\n") ;
		}
	    }
	  if (up->alignedLengthDistribution)
	    {
	      long int j = 0 ;
	      int mode = 0 ;
	      int i, iMax = arrayMax (up->alignedLengthDistribution) ;
	      memset (LD, 0, sizeof (LD)) ;
	      if (iMax)
		{
		  long int *xp = arrp (up->alignedLengthDistribution, 0, long int) ;
		  for (i = 0 ; i < iMax ; i++, xp++)
		    {
		      j += *xp ;
		      LD[6] += i * (*xp) ;
		      if (*xp > LD[5])
			{ LD[5] = *xp ; mode = i ; }
		    }
		  LD[5] = mode ;
		  LD[6] = j ? LD[6]/j : 0 ; /* average */
		  /* construct the cumulated distrib */  
		  xp = arrp (up->alignedLengthDistribution, 0, long int) ;
		  for (xp++, i = 1 ; i < iMax ; i++, xp++)
		    {
		      xp[0] += xp[-1] ;
		      if (! LD[0] && *xp >= j/100) LD[0] = i ;
		      if (! LD[1] && *xp >= 5*j/100) LD[1] = i ;
		      if (! LD[2] && *xp >= 50*j/100) LD[2] = i ;
		      if (! LD[3] && *xp >= 95*j/100) LD[3] = i ;
		      if (! LD[4] && *xp >= 99*j/100) LD[4] = i ;
		    }
		  aceOutf (ao, "%s\tAligned_length_distribution_1_5_50_95_99_mode_av\tiiiiiii", runNam) ;
		  for (i=0;i<7;i++)
		    aceOutf (ao, "\t%ld", LD[i]) ;
		  aceOutf (ao, "\n") ;
		}
	    }

	  if (up->insertLengthDistribution && arrayMax (up->insertLengthDistribution))
	    {
	      long int j = 0 ;
	      int mode = 0 ;
	      int i, iMax = arrayMax (up->insertLengthDistribution) ;
	      long int *xp = arrp (up->insertLengthDistribution, 0, long int) ;

	      memset (LD, 0, sizeof(LD)) ;
	      for (i = 0 ; i < iMax ; i++, xp++)
		{
		  j += *xp ;
		  LD[6] += i * (*xp) ;
		  if (*xp > LD[5])
		    { LD[5] = *xp ; mode = i ; }
		}
	      LD[5] = mode ;
	      LD[6] = j ? LD[6]/j : 0 ; /* average */
	      /* construct the cumulated distrib */
	      xp = arrp (up->insertLengthDistribution, 0, long int) ;
	      for (i = 1 ; i < iMax ; i++, xp++)
		{
		  xp[0] += xp[-1] ;
		  if (! LD[0] && *xp >= j/100) LD[0] = i ;
		  if (! LD[1] && *xp >= 5*j/100) LD[1] = i ;
		  if (! LD[2] && *xp >= 50*j/100) LD[2] = i ;
		  if (! LD[3] && *xp >= 95*j/100) LD[3] = i ;
		  if (! LD[4] && *xp >= 99*j/100) LD[4] = i ;
		}
	      aceOutf (ao, "%s\tInsertLength_distribution_1_5_50_95_99_mode_av\tiiiiiii", runNam) ;
	      for (i=0;i<7;i++)
		aceOutf (ao, "\t%ld", LD[i]) ;
	      aceOutf (ao, "\n") ;
	    }
	  
	  for (int ii = 1 ; ii < 2 ; ii++)
	    aceOutf (ao, "%s\tReads_Aligned_once\tift\t%ld\t%.3f\tof_aligned_reads\n"
		     , runNam
		     , up->nMultiAligned[ii]
		     , 100.0 * up->nMultiAligned[ii]/(.000001 + up->nMultiAligned[0]) 
		     ) ;
	  for (int ii = 2 ; ii < 11 ; ii++)
	    if (up->nMultiAligned[ii]) 
	      aceOutf (ao, "%s\tReads_multi_aligned__%d\tift\t%ld\t%.3f\tof_aligned_reads\n"
		       , runNam, ii
		       , up->nMultiAligned[ii]
		       , 100.0 * up->nMultiAligned[ii]/(.000001 + up->nMultiAligned[0])
		       ) ;
	  int n = up->nMultiAligned[0] - up->nMultiAligned[1] ;
	  if (n)
	    aceOutf (ao, "%s\tReads_aligned_several_times\tift\t%ld\t%.3f\tof_raw_reads\n"
		   , runNam, n 
		   , (100.0 * n)/(.000001 + up->p.nReads)
		   ) ;

	  for (int ii = 1 ; ii < 256 ; ii++)
	    {
	      if (up->nBasesAlignedPerTargetClass[ii])
		aceOutf (ao, "%s\tBases_aligned_in_class_%c\tift\t%ld\t%.3f\tof_aligned_bases_per_class\n"
			 , runNam, ii
			 , up->nBasesAlignedPerTargetClass[ii]
			 , 100.0 * up->nBasesAlignedPerTargetClass[ii]/(.000001 + up->nBasesAlignedPerTargetClass[0]) 
			 ) ;
	    }

	  long int f0 = up->RF[0] ;
	  long int r0 = up->RR[0] ;
	  long int t0 = f0 + r0 ;
	  for (int ii = 1 ; ii < 256 ; ii++)
	    {
	      long int f = up->RF[ii] ;
	      long int r = up->RR[ii] ;
	      long int t = f + r ;
	      if (t)
		{	
		  aceOutf (ao, "%s\tReads_aligned_in_class_%c\titititftft\t%ld\tany\t%ld\tpositive_strand,\t%ld\tnegative_strand,\t",
			   runNam, ii, t, f, r) ;
		  aceOutPercent (ao, (100.0*f) / t) ;
		  aceOut (ao, "%\tpositive_strand_alignments,\t") ;
		  aceOutPercent (ao, (100.0*t) / t0) ;
		  aceOut (ao, "%\tof_all_classes.\n") ;
		}
	    }

	  f0 = up->BF[0] ;
	  r0 = up->BR[0] ;
	  t0 = f0 + r0 ;
	  for (int ii = 1 ; ii < 256 ; ii++)
	    {
	      long int f = up->BF[ii] ;
	      long int r = up->BR[ii] ;
	      long int t = f + r ;
	      if (t)
		{	
		  aceOutf (ao, "%s\tBases_aligned_in_class_%c\titititftft\t%ld\tany\t%ld\tpositive_strand,\t%ld\tnegative_strand,\t", runNam, ii, t, f, r) ;
		  aceOutPercent (ao, (100.0*f) / t) ;
		  aceOut (ao, "%\tpositive_strand_alignments,\t") ;
		  aceOutPercent (ao, (100.0*t) / t0) ;
		  aceOut (ao, "%\tof_all_classes.\n") ;
		}
	    }
	}
    }
  ac_free (h) ;

  return ;    
} /* saRunStatExport */

/**************************************************************/
