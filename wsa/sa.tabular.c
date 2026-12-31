/*
 * sa.tabular.c

 * This module is part of the sortalign package
 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH
 * Created February 26, 2026

 * This code is public.

 * saAlignWalk gives an exact base by base description of an alignment: coordinates, number of errors, BTOP and CIGAR
 *   it is used here and in sa.sam.c, so the 2 formats always agree

 * This code exports the alignments in the tabular format of Magic-BLAST, one file per run
 *   The format is described in https://ncbi.github.io/magicblast/doc/output.html
 *   There is one line per alignment, i.e. all the exons of a chain are on the same line
 *   There are 25 columns

 *   1: read identifier, followed by /1 or /2 if the reads are paired
 *   2: target identifier
 *   3: percent identity = 100 * matches / (matches + mismatches + inserted bases + deleted bases), the introns are not counted
 *   4, 5, 6: not used (0)
 *   7, 8: first and last aligned base of the read, starting at 1, always increasing
 *   9, 10: corresponding positions on the target, starting at 1, decreasing if the read aligns on the minus strand
 *   11, 12: not used (0.0 and 99, as in Magic-BLAST)
 *   13: score of the alignment, sum over the exons
 *   14: strand of the read, always plus
 *   15: strand of the target, plus or minus
 *   16: length of the read
 *   17: BTOP string, see below
 *   18: number of alignments of this read
 *   19: not used (-)
 *   20: compartment, block:number, shared by the two reads of a pair, but by no other alignments of the run
 *   21: left overhang, complement of the unaligned bases preceding the alignment, 30 bases at most, or -
 *   22: right overhang, unaligned bases following the alignment, 30 bases at most, or -
 *   23: target of the other read of the pair, or - if it is the same or if there is no pair
 *   24: position of the first aligned base of the other read, negative if the pair is divergent, or - if there is no pair
 *   25: composite score, sum of the scores of the 2 reads of the pair

 * The BTOP string is given in the orientation of the read
 *   57      : 57 matching bases
 *   AG      : mismatch, A in the read, G in the target
 *   A-      : A is inserted in the read
 *   -G      : G is deleted from the read
 *   ^1234^  : intron of 1234 bases
 *   _12_    : 12 bases of the read are not aligned between 2 exons
 *   %12%    : 12 bases of the target are missing from the read between 2 exons
 */

#include "sa.h"

#define OVERHANG_TAB_MAX 30
#define INTRON_TAB_MIN 21   /* a shorter gap is a deletion, as in sa.sam.c */

typedef struct cigarOpStruct { char type ; int n ; } CIGAROP ;

typedef struct btopStruct {
  vTXT txt ;                        /* BTOP string, may be zero */
  Array ops ;                       /* CIGAROP in the orientation of the read, may be zero */
  int run ;                         /* matching bases, not yet exported */
  int nMatch, nSub, nIns, nDel ;
  BOOL started ;
  int x1, a1 ;                      /* first aligned base */
  int x2, a2 ;                      /* last aligned base */
} BTOP ;

/*********************************************************************/
/* register a cigar operation, merge the successive operations of the same type */
static void btopCigar (BTOP *bt, char type, int n)
{
  if (bt->ops)
    {
      int iMax = arrayMax (bt->ops) ;
      CIGAROP *op = iMax ? arrp (bt->ops, iMax - 1, CIGAROP) : 0 ;

      if (! op || op->type != type)
	{ op = arrayp (bt->ops, iMax, CIGAROP) ; op->type = type ; op->n = 0 ; }
      op->n += n ;
    }
} /* btopCigar */

/*********************************************************************/
/* register nMatch matching bases, or flush them if nMatch == 0 */
static void btopMatch (BTOP *bt, int nMatch)
{
  if (nMatch)
    { bt->run += nMatch ; bt->nMatch += nMatch ; }
  else if (bt->run)
    {
      if (bt->txt) vtxtPrintf (bt->txt, "%d", bt->run) ;
      btopCigar (bt, 'M', bt->run) ;
      bt->run = 0 ;
    }
} /* btopMatch */

/*********************************************************************/

static void btopPair (BTOP *bt, char ccRead, char ccTarget)
{
  btopMatch (bt, 0) ;
  if (bt->txt) vtxtPrintf (bt->txt, "%c%c", ccRead, ccTarget) ;
  btopCigar (bt, ccTarget == '-' ? 'I' : (ccRead == '-' ? 'D' : 'M'), 1) ;
} /* btopPair */

/*********************************************************************/

static char tabBase (Array dna, int x)  /* bio coordinates */
{
  return (x >= 1 && x <= arrayMax (dna)) ? ace_upper (dnaDecodeChar[(int) arr (dna, x - 1, unsigned char)]) : 'N' ;
} /* tabBase */

/*********************************************************************/
/* register an ungapped block of n bases starting at x in the read and at a in the target
 * The bases are compared, so we only trust the list of errors for the position of the gaps
 * If this block overlaps the previous exon, on the read or on the target, its first bases are skipped
 */
static void btopBlock (BTOP *bt, Array dna, Array dnaG, int x, int a, int n, BOOL *isNewExonp)
{
  if (*isNewExonp)
    {
      if (bt->started)
	{
	  int dx = x - bt->x2 - 1 ;
	  int da = a - bt->a2 - 1 ;
	  int skip = dx < da ? -dx : -da ;
	  
	  if (skip > 0)
	    { x += skip ; a += skip ; n -= skip ; dx += skip ; da += skip ; }
	  if (n <= 0)
	    return ;
	  
	  btopMatch (bt, 0) ;
	  if (dx > 0)
	    {
	      if (bt->txt) vtxtPrintf (bt->txt, "_%d_", dx) ;
	      btopCigar (bt, 'I', dx) ; /* S is only allowed at the ends of a cigar */
	      bt->nIns += dx ;
	    }
	  if (da >= INTRON_TAB_MIN)
	    {
	      if (bt->txt) vtxtPrintf (bt->txt, "^%d^", da) ;
	      btopCigar (bt, 'N', da) ;
	    }
	  else if (da > 0)
	    {
	      if (bt->txt) vtxtPrintf (bt->txt, "%%%d%%", da) ;
	      btopCigar (bt, 'D', da) ;
	      bt->nDel += da ;
	    }
	}
      else if (n > 0)
	{ bt->started = TRUE ; bt->x1 = x ; bt->a1 = a ; }
      else
	return ;
      *isNewExonp = FALSE ;
    }
  if (n <= 0)
    return ;

  for (int i = 0 ; i < n ; i++)
    {
      char ccR = tabBase (dna, x + i) ;
      char ccT = tabBase (dnaG, a + i) ;
      if (ccR == ccT && ccR != 'N')
	btopMatch (bt, 1) ;
      else
	{ btopPair (bt, ccR, ccT) ; bt->nSub++ ; }
    }
  bt->x2 = x + n - 1 ;
  bt->a2 = a + n - 1 ;
} /* btopBlock */

/*********************************************************************/
/* register one exon, dnaG is the target in the orientation of the read, and a1 is the position of x1 on this strand
 * return FALSE if this exon cannot be attached, because it does not extend the previous exons on the read or on the target
 */
static BOOL btopExon (BTOP *bt, ALIGN *ap, Array dna, Array dnaG, int a1)
{
  Array errors = ap->errors && arrayExists (ap->errors) ? ap->errors : 0 ;
  int iMax = errors ? arrayMax (errors) : 0 ;
  int x = ap->x1, a = a1 ;
  BOOL isNewExon = TRUE ;

  for (int ii = 0 ; ii < iMax ; ii++)
    {
      A_ERR *ep = arrp (errors, ii, A_ERR) ;
      int xs = ep->iShort + 1 ;
      int nIns = 0, nDel = 0 ;
      
      if (xs < x || xs > ap->x2)  /* this error does not belong to the exported part of the exon */
	continue ;
      switch (ep->type)
	{
	case INSERTION: nIns = 1 ; break ;
	case INSERTION_DOUBLE: nIns = 2 ; break ;
	case INSERTION_TRIPLE: nIns = 3 ; break ;
	case TROU: nDel = 1 ; break ;
	case TROU_DOUBLE: nDel = 2 ; break ;
	case TROU_TRIPLE: nDel = 3 ; break ;
	default: break ;         /* substitutions are found while comparing the bases */
	}
      if (! nIns && ! nDel)
	continue ;
      
      btopBlock (bt, dna, dnaG, x, a, xs - x, &isNewExon) ;
      a += xs - x ;
      x = xs ;
      if (! isNewExon)
	{
	  for (int i = 0 ; i < nIns ; i++)
	    btopPair (bt, tabBase (dna, x + i), '-') ;
	  for (int i = 0 ; i < nDel ; i++)
	    btopPair (bt, '-', tabBase (dnaG, a + i)) ;
	  bt->nIns += nIns ;
	  bt->nDel += nDel ;
	  if (nIns) bt->x2 = x + nIns - 1 ;
	  if (nDel) bt->a2 = a + nDel - 1 ;
	}
      x += nIns ;
      a += nDel ;
    }
  btopBlock (bt, dna, dnaG, x, a, ap->x2 - x + 1, &isNewExon) ;
  return ! isNewExon ;
} /* btopExon */

/*********************************************************************/
/* Describe an alignment formed of n exons, ap is the first one
 * Return the number of exons actually described, it is less than n if the exons are not colinear
 *   in this case, the caller should call again to describe the remaining exons
 * On return *wp gives the coordinates and the number of errors, btop and cigar are optional
 *   the BTOP string is in the orientation of the read, the CIGAR in the orientation of the target
 */
int saAlignWalk (const PP *pp, BB *bb, ALIGN *ap, int n, ALIGNWALK *wp, vTXT btop, vTXT cigar)
{
  AC_HANDLE h = cigar ? ac_new_handle () : 0 ;
  BOOL isUp = ap->a1 > ap->a2 ? TRUE : FALSE ;
  Array dna = arr (bb->dnas, ap->read, Array) ;
  Array dnaG = arr (isUp ? pp->bbG.dnasR : pp->bbG.dnas, ap->chrom >> 1, Array) ;
  int ln = arrayMax (dnaG) ;
  int nExons = 0 ;
  BTOP bt ;

  memset (wp, 0, sizeof (ALIGNWALK)) ;
  memset (&bt, 0, sizeof (BTOP)) ;
  if (btop) vtxtClear (btop) ;
  if (cigar) vtxtClear (cigar) ;
  bt.txt = btop ;
  bt.ops = cigar ? arrayHandleCreate (64, CIGAROP, h) : 0 ;

  while (nExons < n && btopExon (&bt, ap + nExons, dna, dnaG, isUp ? ln - ap[nExons].a1 + 1 : ap[nExons].a1))
    nExons++ ;
  btopMatch (&bt, 0) ;

  if (nExons)
    {
      wp->x1 = bt.x1 ; wp->x2 = bt.x2 ;
      wp->a1 = isUp ? ln - bt.a1 + 1 : bt.a1 ;
      wp->a2 = isUp ? ln - bt.a2 + 1 : bt.a2 ;
      wp->nMatch = bt.nMatch ; wp->nSub = bt.nSub ;
      wp->nIns = bt.nIns ; wp->nDel = bt.nDel ;
    }
  if (nExons && cigar)
    {
      int iMax = arrayMax (bt.ops) ;
      int clip1 = bt.x1 - 1, clip2 = arrayMax (dna) - bt.x2 ;  /* bases not aligned at the ends of the read */
      
      if (isUp)
	{ int dummy = clip1 ; clip1 = clip2 ; clip2 = dummy ; }
      if (clip1 > 0)
	vtxtPrintf (cigar, "%dS", clip1) ;
      for (int i = 0 ; i < iMax ; i++)
	{
	  CIGAROP *op = arrp (bt.ops, isUp ? iMax - 1 - i : i, CIGAROP) ;
	  vtxtPrintf (cigar, "%d%c", op->n, op->type) ;
	}
      if (clip2 > 0)
	vtxtPrintf (cigar, "%dS", clip2) ;
    }
  ac_free (h) ;
  return nExons ;
} /* saAlignWalk */

/*********************************************************************/
/* the overhangs are read away from the alignment */
static const char *tabOverhang (char *buf, Array dna, int x1, int x2, BOOL isLeft)
{
  int n = isLeft ? x1 - 1 : arrayMax (dna) - x2 ;

  if (n <= 0)
    return "-" ;
  if (n > OVERHANG_TAB_MAX)
    n = OVERHANG_TAB_MAX ;
  for (int i = 0 ; i < n ; i++)
    buf[i] = isLeft ?
      ace_upper (dnaDecodeChar[(int) complementBase (arr (dna, x1 - 2 - i, unsigned char))]) :
      tabBase (dna, x2 + 1 + i) ;
  buf[n] = 0 ;
  return buf ;
} /* tabOverhang */

/*********************************************************************/
/* export the n exons of an alignment, ap is the first one, on a single line
 * return the number of exons actually exported on this line, it is less than n if the exons are not colinear
 */
static int tabExportOne (ACEOUT ao, const PP *pp, BB *bb, vTXT txt, ALIGN *ap, int n, int compartment)
{
  DICT *dictG = pp->bbG.dict ;
  int chrom = ap->chrom >> 1 ;
  BOOL isUp = ap->a1 > ap->a2 ? TRUE : FALSE ;
  Array dna = arr (bb->dnas, ap->read, Array) ;
  char buf[OVERHANG_TAB_MAX + 1] ;
  ALIGNWALK wk ;
  int nExons = saAlignWalk (pp, bb, ap, n, &wk, txt, 0) ;

  if (! nExons)  /* empty exon, should never happen */
    return 1 ;

  /* 1 2: identifiers */
  aceOut (ao, dictName (bb->dict, ap->read >> 1)) ;
  if (bb->runStat.p.nPairs > 0)
    aceOut (ao, ap->read & 0x1 ? "/2" : "/1") ;
  aceOut (ao, "\t") ;
  aceOut (ao, dictName (dictG, chrom)) ;
  /* 3: percent identity */
  aceOut (ao, "\t") ;
  aceOutPercent (ao, 100.0 * wk.nMatch / (wk.nMatch + wk.nSub + wk.nIns + wk.nDel)) ;
  /* 4 5 6: not used */
  aceOut (ao, "\t0\t0\t0\t") ;
  /* 7 8: coordinates on the read */
  aceOutInt (ao, wk.x1) ;
  aceOut (ao, "\t") ;
  aceOutInt (ao, wk.x2) ;
  /* 9 10: coordinates on the target */
  aceOut (ao, "\t") ;
  aceOutInt (ao, wk.a1) ;
  aceOut (ao, "\t") ;
  aceOutInt (ao, wk.a2) ;
  /* 11 12: not used */
  aceOut (ao, "\t0.0\t99\t") ;
  /* 13: score */
  aceOutInt (ao, ap->chainScore) ;
  /* 14 15: strands */
  aceOut (ao, isUp ? "\tplus\tminus\t" : "\tplus\tplus\t") ;
  /* 16: read length */
  aceOutInt (ao, arrayMax (dna)) ;
  /* 17: BTOP */
  aceOut (ao, "\t") ;
  aceOut (ao, vtxtPtr (txt)) ;
  /* 18: number of alignments */
  aceOut (ao, "\t") ;
  aceOutInt (ao, ap->nChains) ;
  /* 19: not used, 20: compartment */
  aceOut (ao, "\t-\t") ;
  aceOutInt (ao, bb->lane) ;
  aceOut (ao, ":") ;
  aceOutInt (ao, compartment) ;
  /* 21 22: overhangs */
  aceOut (ao, "\t") ;
  aceOut (ao, tabOverhang (buf, dna, wk.x1, wk.x2, TRUE)) ;
  aceOut (ao, "\t") ;
  aceOut (ao, tabOverhang (buf, dna, wk.x1, wk.x2, FALSE)) ;
  /* 23 24: other read of the pair */
  if (ap->mateChrom && ap->mateA1)
    {
      /* mateA1 < mateA2 always, if this read is on the plus strand, the other read starts at mateA2 */
      int mate = isUp ? ap->mateA1 : ap->mateA2 ;
      int me = wk.a1 ;
      BOOL isDivergent = isUp ? me < mate : mate < me ;
      
      aceOut (ao, "\t") ;
      aceOut (ao, ap->mateChrom >> 1 == chrom ? "-" : dictName (dictG, ap->mateChrom >> 1)) ;
      aceOut (ao, "\t") ;
      aceOutInt (ao, isDivergent ? -mate : mate) ;
    }
  else
    aceOut (ao, "\t-\t-") ;
  /* 25: composite score */
  aceOut (ao, "\t") ;
  aceOutInt (ao, ap->pairScore ? ap->pairScore : ap->chainScore) ;
  aceOut (ao, "\n") ;

  return nExons ;
} /* tabExportOne */

/*********************************************************************/
/* the alignments are sorted in saAlignOrder: read, chainScore, chain, chrom, x1
 * hence the 2 reads of a pair are contiguous, and the exons of a chain are in the order of the read
 */
void saExportTabular (ACEOUT ao, const PP *pp, BB *bb)
{
  AC_HANDLE h = ac_new_handle () ;
  long int ii, jj, iMax = bigArrayMax (bb->aligns) ;
  ALIGN *ap ;
  vTXT txt = vtxtHandleCreate (h) ;
  KEYSET pairs = keySetHandleCreate (h) ;  /* compartments of the pairs of the current fragment */
  int fragment = 0, nCompartments = 0 ;

  for (ii = 0 ; ii < iMax ; ii = jj)
    {
      ALIGN *up ;
      int k = 0 ;
      
      ap = bigArrp (bb->aligns, ii, ALIGN) ;
      for (jj = ii, up = ap ; jj < iMax && up->read == ap->read && up->chain == ap->chain && up->chrom == ap->chrom ; jj++)
	up++ ;
      if (! ap->read)
	continue ;
      if (ap->read >> 1 != fragment)
	{ fragment = ap->read >> 1 ; pairs = keySetReCreate (pairs) ; } /* clear the memory */
      /* the chains of a pair have the same number in the 2 reads */
      if (ap->mateChrom)
	k = keySet (pairs, ap->chain) ;
      if (! k)
	k = ++nCompartments ;
      if (ap->mateChrom)
	keySet (pairs, ap->chain) = k ;

      for (int n = jj - ii, dn = 0 ; n > 0 ; n -= dn, ap += dn)
	dn = tabExportOne (ao, pp, bb, txt, ap, n, k) ;
    }

  ac_free (h) ;
} /* saExportTabular */

/*********************************************************************/

ACEOUT saTabularCreateFile (const PP *pp, int run, AC_HANDLE h)
{
  const char *runNam = dictName (pp->runDict, run) ;
  ACEOUT ao = aceOutCreate (pp->outFileName, hprintf (h, ".%s.tab", runNam), pp->gzo, h) ;

  if (! ao)
    messcrash ("Cannot create the tabular file %s%s.tab", pp->outFileName, runNam) ;
  aceOutf (ao, "# MAGIC2 alignments of run %s, in Magic-BLAST tabular format\n", runNam) ;
  aceOut (ao, "# Fields: query acc.\treference acc.\t% identity\tnot used\tnot used\tnot used") ;
  aceOut (ao, "\tquery start\tquery end\treference start\treference end\tnot used\tnot used") ;
  aceOut (ao, "\tscore\tquery strand\treference strand\tquery length\tBTOP\tnum placements\tnot used\tcompartment") ;
  aceOut (ao, "\tleft overhang\tright overhang\tmate reference\tmate ref. start\tcomposite score\n") ;
  return ao ;
} /* saTabularCreateFile */

/*********************************************************************/
/*********************************************************************/
