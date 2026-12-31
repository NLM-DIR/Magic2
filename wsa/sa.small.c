/*
 * analysis if short RNA

 * 1: scan and count all 12-mers in 100k first reads
 * 2: extend the most frequent words, the winner is the adaptor
 * 3: dna2dna -rightClipOn
 * 4: create a table:   dna_word:atgc  BOOL:ref_Id/inRun  char*:ID/run_name
 * 5: sort the table, compress:  dna_word ref_Id(extended via new_1234) run/count//run/count//run/count...
 * 6: sort by total count, map the top of the table via a hash table by scanning the genome

 */

#include "sa.h"
#include "bitset.h"

/* Find the adaptor. in short reads we expect to read it in most sequences */
BOOL saCountKmers (Array adaptor, Array dnas, int run, int KK)
{
  AC_HANDLE h = ac_new_handle () ;
  if (KK > 12) messcrash ("saCountKmers can only count up to KK=12") ;

  Array kMers = arrayHandleCreate (0x1 << (2*KK), int, h) ;
  BOOL ok = FALSE ;
  int ii, iMax = arrayMax (dnas) ;
  unsigned int w = 0, wMax = 0, n = 0,  nMax = 0 ;
  char d2a[4], d2[256] = {0} ;
  d2[A_] = 0 ;
  d2[T_] = 3 ;
  d2[G_] = 1 ;
  d2[C_] = 2 ;

  d2a[0] = 'a' ;
  d2a[3] = 't' ;
  d2a[1] = 'g' ;
  d2a[2] = 'c' ;
  
  /* scan all sequences */
  for (ii = 0 ; ii < iMax ; ii++)
    {
      Array dna = array (dnas, ii, Array) ;
      int j, jMax = dna ? arrayMax(dna) - KK : 0 ;

      if (jMax < 0)
	continue ;
      /* count the KK-mers */
      unsigned char *cp = arrp (dna, 0, unsigned char) ;
      for (j = 0 ; j < KK - 1 ; j++)
	w = (w << 2) | d2[(int)*cp] ;
      for ( ; j < jMax ; j++)
	{
	  w = (w << 2) | d2[(int)*cp] ;
	  n = array (kMers, w, int) + 1 ;
	  array (kMers, w, int) = n ;
	  if (n > nMax) { nMax = n ; wMax = w ; }
	}
    }

  arrayMax (adaptor) = 0 ;
  if (nMax > arrayMax (dnas)/2)
    {
      ok = TRUE ;			  
      /* construct the best word */
      char cc ;
      int nBest ;      

      w = wMax ;
      n = nMax = nBest = array (kMers, w, int) ;
      
      unsigned int w1 = w ;
      char buf[KK+1] ;
      buf[KK] = 0 ;
      for (int i = 0 ; i < KK ; i++)
	{ buf [KK - i - 1] = d2a[w1 & 0x3] ; w1 >>= 2 ; }
      char *vv = strnew (buf, h) ;
      unsigned int aw, tw, gw, cw ;
      int naw, ntw, ngw, ncw ;
      
      /* extend left */
      while (nBest > nMax/2)
	{
	  aw = tw = gw = cw = (w >> 2) ;
	  aw |= 0x0 << (2 * KK) ; naw = array (kMers, aw, int) ; 
	  tw |= 0x3 << (2 * KK) ; ntw = array (kMers, aw, int) ; 
	  gw |= 0x1 << (2 * KK) ; ngw = array (kMers, aw, int) ; 
	  cw |= 0x2 << (2 * KK) ; ncw = array (kMers, aw, int) ; 
	  int nBest = naw ; cc = 'a' ;
	  if (ntw > nBest) { nBest = ntw ; cc = 't' ; } 
	  if (ngw > nBest) { nBest = ngw ; cc = 'g' ; } 
	  if (ncw > nBest) { nBest = ncw ; cc = 'c' ; } 
	  if (nBest < nMax / 2) break ;
	  vv = hprintf (h, "%c%s", cc, vv) ;
	}
      
      /* extend right */
      w = wMax ;
      n = nMax = nBest = array (kMers, w, int) ;
      while (nBest > nMax/2)
	{
	  unsigned int aw, tw, gw, cw ;
	  int n1 = array (kMers, w, int) ;
	  
	  aw = tw = gw = cw = (w << 2) ;
	  aw |= 0x0 ; naw = array (kMers, aw, int) ; 
	  tw |= 0x3 ; ntw = array (kMers, aw, int) ; 
	  gw |= 0x1 ; ngw = array (kMers, aw, int) ; 
	  cw |= 0x2 ; ncw = array (kMers, aw, int) ; 
	  int nBest = naw ; cc = 'a' ;
	  if (ntw > nBest) { nBest = ntw ; cc = 't' ; } 
	  if (ngw > nBest) { nBest = ngw ; cc = 'g' ; } 
	  if (ncw > nBest) { nBest = ncw ; cc = 'c' ; } 
	  if (nBest < n1 / 2) break ;
	  vv = hprintf (h, "%s%c", vv, cc ) ;
	}
      
      fprintf (stderr, "Adaptor : %s %d\n", vv, nMax) ;
      int i ; char *cp ;
      for (i = 0, cp = vv ; *cp ; i++, cp++)
	array (adaptor, i, char) = *cp ;
      dnaEncodeArray (adaptor) ;
    }
  
  ac_free (h) ;
  return ok ;
} /* saCountKMers */

/**************************************************************/
/**************************************************************/
/* Expression of the short targets, i.e. micro-RNAs, declared with a lower-case class in the -T file
 *
 * A short target is itself the feature to be counted, so we count the reads directly, without a wiggle
 * A read may match several short targets equally well, for example the copies of a same micro-RNA
 *   it is shared at the end of the run, in proportion of the unambiguous reads of these targets, or equally if they have none
 *   hence we must first register how many reads match each set of targets
 * A set is represented in a dictionary by the ordered list of the numbers: (target index) << 1 | strand
 *
 *   saShortCount    : in each block, in parallel
 *   saShortCumulate : cumulate the blocks of a run, main thread
 *   saShortExport   : when the run is completed, main thread
 */
void saShortCount (const PP *pp, BB *bb)
{
  AC_HANDLE h = ac_new_handle () ;
  long int ii, jj, iMax = bb->aligns ? bigArrayMax (bb->aligns) : 0 ;
  int lastBigSeq = pp->bbG.lastBigSeq ;
  ALIGN *ap = iMax ? bigArrp (bb->aligns, 0, ALIGN) : 0 ;
  KEYSET ks = keySetHandleCreate (h) ;
  vTXT txt = vtxtHandleCreate (h) ;

  bb->shortSets = dictHandleCreate (1024, bb->h) ;
  bb->shortSetCounts = arrayHandleCreate (1024, long int, bb->h) ;

  for (ii = 0 ; ii < iMax ; ii = jj)
    { /* the alignments of a read are consecutive */
      int read = ap[ii].read ;
      int n = 0, bestScore = 0 ;

      for (jj = ii ; jj < iMax && ap[jj].read == read ; jj++)
	if (ap[jj].chain > 0 && ap[jj].chainScore > bestScore)
	  bestScore = ap[jj].chainScore ;
      if (! read || ! bestScore)
	continue ;
      keySetMax (ks) = 0 ;
      for (long int kk = ii ; kk < jj ; kk++)
	if (ap[kk].chain > 0 && ap[kk].chainScore == bestScore && (ap[kk].chrom >> 1) >= lastBigSeq)
	  keySet (ks, n++) = ap[kk].chrom ^ (read & 0x1) ;  /* flip the second read of a pair */
      if (! n)
	continue ;
      keySetSort (ks) ;
      keySetCompress (ks) ;
      vtxtClear (txt) ;
      for (int i = 0 ; i < keySetMax (ks) ; i++)
	vtxtPrintf (txt, "%s%u", i ? "," : "", keySet (ks, i)) ;
      dictAdd (bb->shortSets, vtxtPtr (txt), &n) ;
      array (bb->shortSetCounts, n, long int) += bb->multiplicity ? arr (bb->multiplicity, read, int) : 1 ;
    }
  ac_free (h) ;
  return ;
} /* saShortCount */

/**************************************************************/
/* Unaligned short reads: edited micro-RNAs, contaminants, sequences absent from the targets ...
 * Some are read many times, and the counts must be cumulated over the whole run.
 *
 * Each block writes in a scratch file its distinct unaligned reads, clipped, with their counts
 * To limit the memory at the end of the run, the reads are split in UNALIGNEDPARTS = 16 parts according to their first 2 bases
 *   the part p of the block number b is the element UNALIGNEDPARTS * b + p of the scratch file
 *   and the parts are analysed one at a time
 * Format of a record: int count, int length, then one char per base
 */
#define UNALIGNEDPARTS 16
#define UNALIGNEDMAX 10000    /* max number of sequences exported per run */
#define UNALIGNEDFACTOR 1000  /* the export stops if the count is over 1000 times lower than the top count */

typedef struct unalignedStruct { const char *cp ; long int n ; int ln ; } UNALI ;

void saUnalignedCollect (const PP *pp, BB *bb)
{
  AC_HANDLE h = ac_new_handle () ;
  long int iMax = bb->aligns ? bigArrayMax (bb->aligns) : 0 ;
  ALIGN *ap = iMax ? bigArrp (bb->aligns, 0, ALIGN) : 0 ;
  int iaMax = arrayMax (bb->dnas) ;
  BitSet isAligned = bitSetCreate (iaMax, h) ;
  int b2n[16] = {0} ;
  
  b2n[A_] = 0 ; b2n[T_] = 1 ; b2n[G_] = 2 ; b2n[C_] = 3 ; /* the other letters, i.e. N, default to 0 */
  bb->unaligned = arrayHandleCreate (UNALIGNEDPARTS, BigArray, bb->h) ;
  for (int p = 0 ; p < UNALIGNEDPARTS ; p++)
    array (bb->unaligned, p, BigArray) = bigArrayHandleCreate (1 << 12, char, bb->h) ;

  for (long int ii = 0 ; ii < iMax ; ii++, ap++)
    if (ap->read)
      bitSet (isAligned, ap->read) ;

  for (int ia = 1 ; ia < iaMax ; ia++)
    {
      Array dna = arr (bb->dnas, ia, Array) ;
      int ln = dna ? arrayMax (dna) : 0 ; /* zero if the read was dropped: too short, low entropy */

      if (ln < 2 || bit (isAligned, ia))
	continue ;
      const char *cp = arrp (dna, 0, char) ;
      int p = 4 * b2n[cp[0] & 0xf] + b2n[cp[1] & 0xf] ;
      BigArray aa = arr (bb->unaligned, p, BigArray) ;
      long int k = bigArrayMax (aa) ;
      int nn[2] ;

      nn[0] = bb->multiplicity ? arr (bb->multiplicity, ia, int) : 1 ;
      nn[1] = ln ;
      bigArray (aa, k + sizeof (nn) + ln - 1, char) = 0 ; /* make room */
      memcpy (bigArrp (aa, k, char), nn, sizeof (nn)) ;
      memcpy (bigArrp (aa, k + sizeof (nn), char), cp, ln) ;
    }
  ac_free (h) ;
  return ;
} /* saUnalignedCollect */

/**************************************************************/

void saShortInit (PP *pp)
{
  int iMax = arrayMax (pp->bbG.dnas), runMax = dictMax (pp->runDict) + 1 ;

  pp->shortSets = arrayHandleCreate (runMax, DICT*, pp->h) ;
  pp->shortSetCounts = arrayHandleCreate (runMax, Array, pp->h) ;
  pp->unalignedScratches = arrayHandleCreate (runMax, SCR, pp->h) ;
  pp->shortRunDone = keySetHandleCreate (pp->h) ;
  pp->shortTargetLengths = arrayHandleCreate (iMax, int, pp->h) ;
  for (int ii = pp->bbG.lastBigSeq ; ii < iMax ; ii++)
    {
      Array dna = arr (pp->bbG.dnas, ii, Array) ;
      array (pp->shortTargetLengths, ii, int) = dna ? arrayMax (dna) : 0 ;
    }
} /* saShortInit */

/**************************************************************/

void saShortCumulate (PP *pp, BB *bb)
{
  if (bb->shortSets)
    {
      DICT *dict = array (pp->shortSets, bb->run, DICT*) ;
      Array counts = array (pp->shortSetCounts, bb->run, Array) ;

      if (! dict)
	{
	  dict = array (pp->shortSets, bb->run, DICT*) = dictHandleCreate (1024, 0) ;
	  counts = array (pp->shortSetCounts, bb->run, Array) = arrayHandleCreate (1024, long int, 0) ;
	}
      for (int i = 1 ; i <= dictMax (bb->shortSets) ; i++)
	{
	  int k = 0 ;
	  dictAdd (dict, dictName (bb->shortSets, i), &k) ;
	  array (counts, k, long int) += arr (bb->shortSetCounts, i, long int) ;
	}
    }
  if (bb->unaligned)
    {
      SCR scr = array (pp->unalignedScratches, bb->run, SCR) ;
      
      if (! scr)
	scr = array (pp->unalignedScratches, bb->run, SCR) = scratchCreate (0, 0) ;
      for (int p = 0 ; p < UNALIGNEDPARTS ; p++)
	scratchPut (scr, arr (bb->unaligned, p, BigArray)) ;
    }
} /* saShortCumulate */

/**************************************************************/
/* read a set of short targets, see saShortCount */
static void shortSetParse (KEYSET ks, const char *cp)
{
  int n = 0 ;
  
  keySetMax (ks) = 0 ;
  while (*cp)
    {
      char *cq = 0 ;
      keySet (ks, n++) = strtoul (cp, &cq, 10) ;
      cp = (*cq == ',' ? cq + 1 : cq) ;
    }
} /* shortSetParse */

/**************************************************************/
/* Strand of the reads relative to the short targets
 * use the strand of the run, if known, i.e. from the introns or from the option --strand
 * otherwise, micro-RNA libraries have no introns, apply the same limits to the reads aligned on the short targets
 */
static int shortStrand (const PP *pp, int run, DICT *dict, Array counts, KEYSET ks)
{
  RUNPAR rp ;
  int strand = saRunStrand (pp, run) ;
  long int n[2] = {0, 0} ;
  
  saRunParGet (run, &rp) ;
  if (strand || rp.strand)
    return strand ;
  for (int i = 1 ; i <= dictMax (dict) ; i++)
    {
      shortSetParse (ks, dictName (dict, i)) ;
      if (keySetMax (ks) == 1)
	n[keySet (ks, 0) & 0x1] += arr (counts, i, long int) ;
    }
  if (100 * n[0] > 60 * (n[0] + n[1]) && n[0] > 3)
    return 1 ;
  if (100 * n[0] < 40 * (n[0] + n[1]) && n[1] > 3)
    return -1 ;
  return 0 ;
} /* shortStrand */

/**************************************************************/

static void shortCountsExport (PP *pp, int run)
{
  AC_HANDLE h = ac_new_handle () ;
  DICT *dict = array (pp->shortSets, run, DICT*) ;
  Array counts = array (pp->shortSetCounts, run, Array) ;
  KEYSET ks = keySetHandleCreate (h) ;
  int strand = shortStrand (pp, run, dict, counts, ks) ;
  int iMax = arrayMax (pp->shortTargetLengths) ;
  Array uu = arrayHandleCreate (2 * iMax, double, h) ; /* unambiguous reads */
  Array aa = arrayHandleCreate (2 * iMax, double, h) ; /* all reads */
  const char *runNam = dictName (pp->runDict, run) ;

  array (uu, 2 * iMax, double) = 0 ; array (aa, 2 * iMax, double) = 0 ; /* make room */
  /* uu and aa are indexed by  2 * target + (0: reads on the expected strand or unstranded library, 1: antisense reads)
   * pass 0 : count the unambiguous reads
   * pass 1 : share the ambiguous reads
   */
  for (int pass = 0 ; pass < 2 ; pass++)
    for (int i = 1 ; i <= dictMax (dict) ; i++)
      {
	double n = arr (counts, i, long int) ;
	int j, k, kMax ;

	shortSetParse (ks, dictName (dict, i)) ;
	for (j = 0 ; j < keySetMax (ks) ; j++)
	  if (strand == 0)
	    keySet (ks, j) &= ~0x1 ;
	  else if (strand < 0)
	    keySet (ks, j) ^= 0x1 ;
	keySetSort (ks) ;
	keySetCompress (ks) ;
	/* if some targets are on the expected strand, forget the antisense matches */
	for (j = k = 0 ; j < keySetMax (ks) ; j++)
	  if (! (keySet (ks, j) & 0x1))
	    keySet (ks, k++) = keySet (ks, j) ;
	if (k)
	  keySetMax (ks) = k ;
	kMax = keySetMax (ks) ;
	if (! pass)
	  {
	    if (kMax == 1)
	      arr (uu, keySet (ks, 0), double) += n ;
	  }
	else
	  {
	    double z = 0 ;
	    for (j = 0 ; j < kMax ; j++)
	      z += arr (uu, keySet (ks, j), double) ;
	    for (j = 0 ; j < kMax ; j++)
	      arr (aa, keySet (ks, j), double) += (z > 0 ? n * arr (uu, keySet (ks, j), double) / z : n / kMax) ;
	  }
      }

  ACEOUT ao = aceOutCreate (hprintf (h, "%s%s.shortCounts.tsf", pp->outFileName, runNam), 0, pp->gzo, h) ;
  aceOutDate (ao, "##", "Number of reads aligned on each short target, the ambiguous reads are shared") ;
  aceOutf (ao, "## Run %s: %s library\n", runNam, strand > 0 ? "forward stranded" : (strand < 0 ? "reverse stranded" : "unstranded")) ;
  aceOutf (ao, "#Short_target\tRun\tFormat\tClass\tLength\tReads\tUnambiguous_reads\tAntisense_reads\n") ;
  for (int ii = pp->bbG.lastBigSeq ; ii < iMax ; ii++)
    if (arr (aa, 2*ii, double) + arr (aa, 2*ii + 1, double) > 0)
      {
	const char *nam = dictName (pp->bbG.dict, ii) ;
	aceOutf (ao, "%s\t%s\ttifif\t%c\t%d\t%.2f\t%.0f\t%.2f\n"
		 , nam + 2, runNam
		 , *nam
		 , arr (pp->shortTargetLengths, ii, int)
		 , arr (aa, 2*ii, double)
		 , arr (uu, 2*ii, double)
		 , arr (aa, 2*ii + 1, double)
		 ) ;
      }
  ac_free (h) ;
  return ;
} /* shortCountsExport */

/**************************************************************/

static int unaliSeqOrder (const void *va, const void *vb)
{
  const UNALI *up = va, *vp = vb ;
  int n = memcmp (up->cp, vp->cp, up->ln < vp->ln ? up->ln : vp->ln) ;
  return n ? n : up->ln - vp->ln ;
} /* unaliSeqOrder */

static int unaliCountOrder (const void *va, const void *vb)
{
  const UNALI *up = va, *vp = vb ;
  if (up->n != vp->n)
    return up->n > vp->n ? -1 : 1 ;
  return unaliSeqOrder (va, vb) ;  /* otherwise the order would not be reproducible */
} /* unaliCountOrder */

/**************************************************************/

static void unalignedExport (PP *pp, int run)
{
  AC_HANDLE h = ac_new_handle () ;
  SCR scr = array (pp->unalignedScratches, run, SCR) ;
  int nBlocks = scratchCount (scr) / UNALIGNEDPARTS ;
  BigArray best = bigArrayHandleCreate (2 * UNALIGNEDMAX, UNALI, h) ;
  UNALI *up, *vp ;
  long int ii, jj ;
  
  for (int p = 0 ; p < UNALIGNEDPARTS ; p++)
    {
      AC_HANDLE h1 = ac_new_handle () ;
      BigArray uu = bigArrayHandleCreate (1 << 16, UNALI, h1) ;

      for (int b = 0 ; b < nBlocks ; b++)
	{
	  BigArray aa = scratchGet (scr, UNALIGNEDPARTS * b + p, 0, char, h1) ;
	  long int k, kMax = bigArrayMax (aa) ;
	  int nn[2] ;
	  
	  for (k = 0 ; k < kMax ; k += sizeof (nn) + nn[1])
	    {
	      memcpy (nn, bigArrp (aa, k, char), sizeof (nn)) ;
	      up = bigArrayp (uu, bigArrayMax (uu), UNALI) ;
	      up->n = nn[0] ; up->ln = nn[1] ;
	      up->cp = bigArrp (aa, k + sizeof (nn), char) ;
	    }
	}
      if (bigArrayMax (uu))
	{ /* cumulate the counts, and select the most frequent sequences of this part */
	  bigArraySort (uu, unaliSeqOrder) ;
	  for (ii = 1, jj = 0, up = vp = bigArrp (uu, 0, UNALI) ; ii < bigArrayMax (uu) ; ii++)
	    {
	      up++ ;
	      if (unaliSeqOrder (up, vp))
		{ vp++ ; jj++ ; *vp = *up ; }
	      else
		vp->n += up->n ;
	    }
	  bigArrayMax (uu) = jj + 1 ;
	  bigArraySort (uu, unaliCountOrder) ;
	  if (bigArrayMax (uu) > UNALIGNEDMAX)
	    bigArrayMax (uu) = UNALIGNEDMAX ;
	  for (ii = 0, up = bigArrp (uu, 0, UNALI) ; ii < bigArrayMax (uu) ; ii++, up++)
	    {
	      if (UNALIGNEDFACTOR * up->n < bigArrp (uu, 0, UNALI)->n)
		break ;
	      vp = bigArrayp (best, bigArrayMax (best), UNALI) ;
	      *vp = *up ;
	      vp->cp = halloc (up->ln + 1, h) ;
	      for (int i = 0 ; i < up->ln ; i++)
		((char *) vp->cp) [i] = dnaDecodeChar[(int) up->cp[i]] ;
	    }
	}
      ac_free (h1) ;
    }

  ACEOUT ao = aceOutCreate (hprintf (h, "%s%s.unaligned.tsv", pp->outFileName, dictName (pp->runDict, run)), 0, pp->gzo, h) ;
  bigArraySort (best, unaliCountOrder) ;
  for (ii = 0 ; ii < bigArrayMax (best) && ii < UNALIGNEDMAX ; ii++)
    {
      up = bigArrp (best, ii, UNALI) ;
      if (UNALIGNEDFACTOR * up->n < bigArrp (best, 0, UNALI)->n)
	break ;
      aceOutf (ao, "%s\t%ld\n", up->cp, up->n) ;
    }
  ac_free (h) ;
  return ;
} /* unalignedExport */

/**************************************************************/
/* called when all the blocks of the run are cumulated, exports the tables and releases the memory and the scratch file */
void saShortExport (PP *pp, int run)
{
  if (keySet (pp->shortRunDone, run))
    return ;
  keySet (pp->shortRunDone, run) = 1 ;
  if (array (pp->shortSets, run, DICT*))
    {
      shortCountsExport (pp, run) ;
      ac_free (arr (pp->shortSets, run, DICT*)) ;
      ac_free (arr (pp->shortSetCounts, run, Array)) ;
    }
  if (array (pp->unalignedScratches, run, SCR))
    {
      unalignedExport (pp, run) ;
      ac_free (arr (pp->unalignedScratches, run, SCR)) ;
    }
} /* saShortExport */

/**************************************************************/
/**************************************************************/
/**************************************************************/
