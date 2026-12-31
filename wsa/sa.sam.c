/*
 * sa.sam.c

 * This module is part of the sortalign package
 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH
 * Created April 18, 2025
 * Authors: Danielle Thierry-Mieg, Jean Thierry-Mieg, Greg Boratyn, NCBI/NLM/NIH

 * This code is public.
 * This code handles the sam format
 * Given an alignment in internal format (ALI structures and _ERR) it exports a sam file
 */

#include "sa.h"
#include "sa.parse.h"

/*********************************************************************/
/*********************************************************************/

/* export  SAM
 * hits is  in pExportSamOrder
 * so organized by  read/target/chain in the orientation of the target 
 * as befits a good Cuban CIGAR
 */

/* The CIGAR is computed base by base in sa.tabular.c: saAlignWalk */

/*********************************************************************/

/* number of exons of the chain starting at ap */
static int samExons (BigArray aligns, ALIGN *ap)
{
  ALIGN *up = ap, *lastp = bigArrp (aligns, bigArrayMax (aligns) - 1, ALIGN) ;

  while (up <= lastp && up->read == ap->read && up->chain == ap->chain && up->chrom == ap->chrom)
    up++ ;
  return up - ap ;
} /* samExons */

/*********************************************************************/
/* Locate the first exon of the primary alignment of a read, given any exon ii of this read
 * This is chain 1, the best alignment or the best pair, or the first alignment if there is no chain 1
 */
static ALIGN *samPrimary (BigArray aligns, long int ii)
{
  long int iMax = bigArrayMax (aligns) ;
  int read = bigArrp (aligns, ii, ALIGN)->read ;
  ALIGN *ap ;

  while (ii > 0 && bigArrp (aligns, ii - 1, ALIGN)->read == read)
    ii-- ;
  for (long int jj = ii ; jj < iMax && (ap = bigArrp (aligns, jj, ALIGN))->read == read ; jj++)
    if (ap->chain == 1)
      return ap ;
  return bigArrp (aligns, ii, ALIGN) ;
} /* samPrimary */

/*********************************************************************/
/* does the alignment ap of a read declare that it is paired to the alignment bp of the other read */
static BOOL samIsPairedTo (ALIGN *ap, ALIGN *bp)
{
  int b1 = bp->chainA1 < bp->chainA2 ? bp->chainA1 : bp->chainA2 ;

  return ap->mateChrom && ap->mateChrom >> 1 == bp->chrom >> 1 && ap->mateA1 == b1 
    && (ap->chainA1 < ap->chainA2) != (bp->chainA1 < bp->chainA2) ;
} /* samIsPairedTo */

/*********************************************************************/
/* Find the alignment of the other read of the pair corresponding to the alignment starting at position ii
 *   if possible its compatible mate, otherwise its primary alignment, or zero if the other read is not aligned
 * The alignments are sorted by read, so the 2 reads of a pair, 2n and 2n+1, are contiguous
 */
static ALIGN *samMate (BigArray aligns, long int ii, BOOL *isCompatiblep)
{
  long int iMax = bigArrayMax (aligns) ;
  ALIGN *ap = bigArrp (aligns, ii, ALIGN), *bp, *bp1 ;
  int read = ap->read, mate = read ^ 0x1 ;
  int step = mate > read ? 1 : -1 ;

  *isCompatiblep = FALSE ;
  while (ii >= 0 && ii < iMax && bigArrp (aligns, ii, ALIGN)->read == read)
    ii += step ;
  if (ii < 0 || ii >= iMax || bigArrp (aligns, ii, ALIGN)->read != mate)
    return 0 ;

  bp1 = samPrimary (aligns, ii) ;
  if (samIsPairedTo (ap, bp1) || samIsPairedTo (bp1, ap))
    { *isCompatiblep = TRUE ; return bp1 ; }
  if (ap->mateChrom)
    {
      while (ii > 0 && bigArrp (aligns, ii - 1, ALIGN)->read == mate)
	ii-- ;
      for ( ; ii < iMax && (bp = bigArrp (aligns, ii, ALIGN))->read == mate ; ii++)
	if (samIsPairedTo (ap, bp))
	  { *isCompatiblep = TRUE ; return bp ; }
    }
  return bp1 ;
} /* samMate */

/*********************************************************************/

/* export the alignment starting at position i0 as a single line, return the number of exported exons
 * isContinuation is set if the exons of a chain are not colinear and cannot be exported on a single line
 */
static int exportOneSam (ACEOUT ao, ACEOUT aoe, const PP *pp, BB *bb, vTXT record, vTXT cigar, long int i0, BOOL isContinuation)
{
  const char *run = dictName (pp->runDict, bb->run) ;
  DICT *dictG = pp->bbG.dict ;
  DICT *dict = bb->dict ;
  ALIGN *ap = bigArrp (bb->aligns, i0, ALIGN) ;
  int flag = 0 ;
  int read = ap->read ;
  int chrom = ap->chrom >> 1 ;
  BOOL isDown = (ap->a1 <= ap->a2 ? TRUE : FALSE)  ;
  /* rc.pairedEnd is not set for the interleaved files, and a fastc file may contain pairs and single reads */
  int read2 = read ^ 0x1 ;
  BOOL pairedEnd = bb->runStat.p.nPairs > 0 && read2 < arrayMax (bb->dnas) && arr (bb->dnas, read2, Array) ? TRUE : FALSE ;
  BOOL isCompatiblePair = FALSE ;
  BOOL mateIsDown = TRUE ;
  int mateChrom = 0, mateA1 = 0, mateA2 = 0 ;  /* other read of the pair, mateA1 <= mateA2 */
  BOOL isSecondary = samPrimary (bb->aligns, i0)->chain == ap->chain ? FALSE : TRUE ;
  BOOL isSupplementary = isContinuation ;
  Array dna = arr (bb->dnas, read, Array) ;
  ALIGNWALK wk ;

  vtxtClear (record)  ;
  
  /* a chain is reported as a single CIGAR */
  int nExons = saAlignWalk (pp, bb, ap, samExons (bb->aligns, ap), &wk, 0, cigar) ;
  if (! nExons)
    { /* should never happen */
      aceOutf (aoe, "ERROR: empty alignment of read %s\n", dictName (dict, read >> 1)) ;
      return 1 ;
    }
  int chainA1 = isDown ? wk.a1 : wk.a2 ;  /* leftmost aligned base on the target */
  int chainA2 = isDown ? wk.a2 : wk.a1 ;

  /* if PAIRS locate mate */
  if (pairedEnd)
    {
      ALIGN *bp = samMate (bb->aligns, i0, &isCompatiblePair) ;
      ALIGNWALK wk2 ;

      if (bp && saAlignWalk (pp, bb, bp, samExons (bb->aligns, bp), &wk2, 0, 0))
	{
	  mateIsDown = (wk2.a1 <= wk2.a2) ? TRUE : FALSE ;
	  mateChrom = bp->chrom >> 1 ;
	  mateA1 = mateIsDown ? wk2.a1 : wk2.a2 ;
	  mateA2 = mateIsDown ? wk2.a2 : wk2.a1 ;
	}
    }
  
  /* there are 11 mandatory columns */
  /* the 2 reads of a pair must have the same name, they are identified by the flags 0x40 and 0x80 */
  vtxtPrintf (record, "%s/%s", run, dictName (dict, read >> 1)) ;
  flag = 0 ;
        /* SAM flag
       * 0x4  0x8 unaligned 
       * 0x10 0x20  target strand
       * 0x80   second read of a pair
       * 0x100  secondary mappings
       * 1   	000000000001 	0x1   template having multiple templates in sequencing (read is paired)
       * 2 	000000000010 	0x2   each segment properly aligned according to the aligner (read mapped in proper pair)
       * 4 	000000000100 	0x4   this segment is unmapped (read1 unmapped)
       * 8 	000000001000 	0x8   next segment in the template unmapped (read2 unmapped)
       * 16 	000000010000 	0x10  this read is minus strand: SEQ being reverse complemented (read1 reverse complemented)
       * 32 	000000100000 	0x20  minus strand read2 : SEQ of the next segment in the template being reverse complemented (read2 reverse complemented)
       * 64 	000001000000 	0x40  the first segment in the template (is read1)
       * 128 	000010000000 	0x80  the last segment in the template (is read2)
       * 256 	000100000000 	0x100 not primary alignment
       * 512 	001000000000 	0x200 alignment fails quality checks
       * 1024 	010000000000 	0x400 PCR or optical duplicate
       * 2048 	100000000000 	0x800 supplementary alignment (e.g. aligner specific, could be a portion of a split read or a tied region)
       */
if (1) 
    {   /* SAM FLAGS */
      /* this read belongs to a pair */
      if (pairedEnd) flag |= 0x1 ;
      /* all segments are well and compatibly aligned */
      if (isCompatiblePair) flag |= 0x2 ;
      /* unmapped read */
      if (! ap->chrom) flag |= 0x4 ;  
      /* orphan pair-mate is unmapped */
      if (pairedEnd && ! mateChrom) flag |= 0x8 ;
      /* the seq is given in the orientation of the genome
       * the flags say if the shown read is the complement of 
       * read found on the machine fastq file 16 == 0x10,  32 == 0x20
       */
      if (! isDown) flag |= 0x10 ;
      if (mateChrom && ! mateIsDown) flag |= 0x20 ;
      /* i am read 1 of a pair or first or central part of a composite */
      if (pairedEnd && ((read & 0x1) == 0)) flag |= 0x40 ;
      /* i am read 2 of a pair, or last or central part of a composite 128 == 0x80*/
      /* notice that central read parts are 0x4 | 0x8 == 0xb0 */
      if (pairedEnd && ((read & 0x1) == 1)) flag |= 0x80 ;
      /* multi-mapping : all have this flag except first one 256 == 0x100 */
      if (isSecondary) flag |= 0x100 ;
      /* read not passing quality filters 512 = 0x200 */
      if (ap->chainScore < 10) flag |= 0x200 ;
      /* i am a PCR duplicate: never used by magic 1024 == 0x400 */
      if (0) flag |= 0x400 ;
      /*  supplementary alignment  2048 == 0x800
       *  diverses  portions du read sont incompatibles
       *  all have this flag except the first one
       */
      if (isSupplementary) flag |= 0x800 ;
    }


  vtxtPrintf (record, "\t%d", flag) ;
  vtxtPrintf (record, "\t%s", dictName (dictG, chrom)) ;

  vtxtPrintf (record, "\t%d", chainA1) ;    
  if (1)
    {
      /* mapping quality, copied from magicBlast */
      int mapq = 255 ; /* 255 means MAPQ value unavailable */
      /* for single alignements, report 60 (like HISAT2) */
      
      if (ap->nTargetRepeats == 1)
	mapq = 60;
      else
	{
	  /* > 1 alignment (like TopHat2 and STAR) */
	  mapq = (int)((-10.0 * log10(1.0 - 1.0 / (double) ap->nTargetRepeats)) + 0.5);
	}
      vtxtPrintf (record, "\t%d", mapq) ;
    }
    
  /* CIGAR, in the orientation of the target */
  vtxtPrintf (record, "\t%s", vtxtPtr (cigar)) ;

  /* other read of the pair */
  if (mateChrom && mateChrom != chrom)
    vtxtPrintf (record, "\t%s\t%d\t0", dictName (dictG, mateChrom), mateA1) ;
  else if (mateChrom)
    { /* length of the template: from the leftmost to the rightmost base of the 2 reads, negative for the rightmost read */
      int tLen = (chainA2 > mateA2 ? chainA2 : mateA2) - (chainA1 < mateA1 ? chainA1 : mateA1) + 1 ;
      
      if (chainA1 > mateA1 || (chainA1 == mateA1 && (read & 0x1)))
	tLen = - tLen ;
      vtxtPrintf (record, "\t=\t%d\t%d", mateA1, tLen) ;
    }
  else
    vtxtPrintf (record, "\t*\t0\t0") ;    
  
  /* export the sequence of the read */
  if (pp->exportSamSequence)
    {
      /* what should we do about clipping the polyA and adaptors ? */
      if (isDown)
	{
	  int i = arrayMax (dna) ;
	  Array dnaR = dnaCopy (dna) ;
	  char *cp = arrp (dnaR, 0, char) ;
	  dnaDecodeArray (dnaR) ;
	  while (i--)
	    { *cp = ace_upper (*cp) ; cp++; }
	  vtxtPrintf (record, "\t%s", arrp (dnaR, 0, char)) ;
	  ac_free (dnaR) ;
	}
      else
	{
	  int i = arrayMax (dna) ;
	  Array dnaR = dnaCopy (dna) ;
	  char *cp = arrp (dnaR, 0, char) ;
	  reverseComplement (dnaR) ;
	  dnaDecodeArray (dnaR) ;
	  while (i--)
	    { *cp = ace_upper (*cp) ; cp++; }
	  vtxtPrintf (record, "\t%s", arrp (dnaR, 0, char)) ;
	  ac_free (dnaR) ;
	}
    }
  else
    vtxtPrintf (record, "\t*") ;
  
  if (pp->exportSamQuality && bb->saParse && bb->saParse->qualityBuffer)
    {
      unsigned const char *quals = bb->saParse->qualityBuffer ;
      Array records = bb->dnaRecords ;
      DnaRecord *r = (read < arrayMax (records) ? arrp (records, read, DnaRecord) : 0) ;
      unsigned const char *qual = (r && r->xQual ? quals + r->xQual : 0) ;
      if (qual && *qual)
	{
	  if (isDown)
	    {
	      vtxtPrintf (record, "\t%s", qual) ;
	    }
	  else
	    {
	      int ln = ustrlen (qual) ;
	      unsigned char buf[ln + 1] ;
	      for (int i = 0 ; i < ln ; i++)
		buf[i] = qual[ln - i - 1] ;
	      vtxtPrintf (record, "\t%s", buf) ;
	    }
	}
      else
	vtxtPrintf (record, "\t*") ;
    }
  else
    vtxtPrintf (record, "\t*") ;
  
  
  /* end of the 11 mandatory columns */

  
  vtxtPrintf (record, "\tNH:i:%d", ap->nChains) ; /* px->uu */ ;
  vtxtPrintf (record, "\tAS:i:%d", ap->pairScore ? ap->pairScore : ap->chainScore) ;
  vtxtPrintf (record, "\tNM:i:%d", wk.nSub + wk.nIns + wk.nDel) ;
  vtxtPrintf (record, "\tmt:i:%d", bb->multiplicity ? arr (bb->multiplicity, read, int) : 1) ; /* number of identical reads merged in this record */
  /* vtxtPrintf (record, "\tMD:Z:0") ; */
  
  aceOutf (ao, "%s\n", vtxtPtr (record)) ;
  
  return nExons ;
} /* exportOneSam */

/**************************************************************/
int saSamExport (ACEOUT ao, ACEOUT aoe, const PP *pp, BB *bb)
{
  AC_HANDLE h = ac_new_handle () ;
  long int ia, aMax = bigArrayMax (bb->aligns) ;
  vTXT record = vtxtHandleCreate (h) ;
  vTXT cigar = vtxtHandleCreate (h) ;

  for (ia = 0 ; ia < aMax ; )
    {
      ALIGN *ap = bigArrp (bb->aligns, ia, ALIGN) ;
      int n = samExons (bb->aligns, ap) ;

      if (! ap->read)
	ia += n ;
      else  /* usually, the n exons are exported on a single line */
	for (int k = 0 ; k < n ; )
	  {
	    int dk = exportOneSam (ao, aoe, pp, bb, record, cigar, ia, k ? TRUE : FALSE) ;
	    k += dk ; ia += dk ;
	  }
    }
  ac_free (h) ;
  return 1 ;
} /* saSamExport */

/**************************************************************/

ACEOUT saSamCreateFile (const PP *pp, BB *bb, BOOL isError, AC_HANDLE h)
{
  char *VERSION = "0.1.1" ;
  DICT *dictG = pp->bbG.dict ;

  /* never export sam.gz, try to pipe to sam->bam if available unless option sam is set */

  ACEOUT ao = 0 ;

  if (pp->sam || isError)
    {
      char *cmd = hprintf (h, ".%s.sam%s", dictName (pp->runDict, bb->run), isError ? ".error" : "" ) ;
      fprintf (stderr, "SAM_CMD %s\n", cmd) ;
      ao = aceOutCreate (pp->outFileName, cmd, FALSE, h) ;
    }
  else if (pp->bam) /* we need to pipe to samtools */
    {
      char *cmd = hprintf (h, "samtools view - -b -o %s%s.bam", pp->outFileName, dictName (pp->runDict, bb->run)) ;
      fprintf (stderr, "BAM_CMD %s\n", cmd) ;
      ao = aceOutCreateToPipe (cmd , h) ;
    }
  else
    return ao ;
  
  if (! isError)
    {
      /* the separators must be tabs, otherwise samtools refuses the file, the alignments are grouped by read but not sorted */
      aceOutf (ao, "@HD\tVN:1.5\tSO:unsorted\tGO:query\n") ;
      aceOutf (ao, "@PG\tID:1\tPN:Magic\tVN:%s\n", VERSION) ;
      
      for (int chrom = 1 ; chrom <= dictMax (dictG) ; chrom++)
	{
	  Array dna = arr (pp->bbG.dnas, chrom, Array) ;
	  int ln = dna ? arrayMax (dna) : 0 ;
	  aceOutf (ao, "@SQ\tSN:%s\tLN:%d\n", dictName (dictG, chrom), ln) ;
	}
      /* aceOutf (ao, "\tCL:%s", commandBuf) ; */
    }
  return ao ;
} /* saSamCreateFile */

/**************************************************************/
/**************************************************************/
/**************************************************************/

/*
runX/rob1	272	G.chr14.T2T.NC_060938.1	24	1	12M-12N24M

runX/rob1	272	G.chr15.T2T.NC_060939.1	24	1	12M-12N24M
runX/rob1	256	G.chr15.T2T.NC_060939.1	78327069	1	7M29M


runX/rob1	36	1	36	36	1	24	G	-	6	G.chr14.T2T.NC_060938.1	24	1
runX/rob1	36	1	36	36	25	36	G	-	6	G.chr14.T2T.NC_060938.1	12	1


runX/rob1	36	1	36	36	1	24	G	-	6	G.chr15.T2T.NC_060939.1	24	1
runX/rob1	36	1	36	36	25	36	G	-	6	G.chr15.T2T.NC_060939.1	12	1


runX/rob1	36	1	36	36	1	7	G	-	6	G.chr15.T2T.NC_060939.1	78327069	78327075	0	0	-	-	-	-	-	chain 4 1	36
runX/rob1	36	1	36	36	8	36	G	-	6	G.chr15.T2T.NC_060939.1	78327070	78327098	0	0	-	-	-	-	-	chain 4 1	36
*/

#ifdef JUNK

include <htslib/sam.h>
#include <htslib/hts.h>
#include <stdio.h>
#include <stdlib.h>

int main() {
    // Your header (from current SAM export logic)
    sam_hdr_t *header = sam_hdr_init();
    // Populate header: sam_hdr_add_line(header, "HD", "VN", "1.6", NULL); etc.
    // Or parse from string: header = sam_hdr_parse(strlen(your_hdr_str), your_hdr_str);

    // Open BAM output (compressed by default)
    htsFile *out = hts_open("output.bam", "wb");  // "wb" for BAM; "w" for SAM; "wc" for CRAM
    if (!out) {
        fprintf(stderr, "Failed to open BAM file\n");
        exit(1);
    }

    // Write header
    if (sam_hdr_write(out, header) < 0) {
        fprintf(stderr, "Failed to write header\n");
        exit(1);
    }

    // For each alignment (generate or parse your SAM lines)
    bam1_t *aln = bam_init1();  // Create alignment record
    // Example: Fill aln from your data (or parse SAM line with sam_parse1)
    // const char *sam_line = "read1\t0\tchr1\t100\t60\t100M\t*\t0\t0\tSEQ\tQUAL";
    // kstring_t str = {0};
    // kputs(sam_line, &str);
    // sam_parse1(&str, header, aln);

    // Write the alignment
    if (sam_write1(out, header, aln) < 0) {
        fprintf(stderr, "Failed to write alignment\n");
        exit(1);
    }

    // Cleanup
    bam_destroy1(aln);
    sam_hdr_destroy(header);
    hts_close(out);

    return 0;
}
Key Functions (from htslib docs):
hts_open(filename, "wb"): Opens for BAM write.
sam_hdr_write(out, header): Writes header.
sam_write1(out, header, aln): Writes one alignment (bam1_t *aln).
If SAM strings: Use sam_parse1 to convert string to bam1_t.
For streaming: Generate bam1_t directly in your aligner loop (better than SAM strings).

Error Handling: Check returns; use hts_errstr(out) for errors.

Adapt to Your Code:
Replace your SAM writer with BAM: Instead of fprintf(sam_file, ...) , build bam1_t structs (fields like aln->core.tid, aln->data for seq/qual).
If too tied to SAM text: Write SAM to memory buffer, parse back to BAM—inefficient but transitional.
Indexing: Add sam_index_build("output.bam", 0); if needed (requires bai/csi).


This integrates seamlessly, uses ~same memory as SAM export, and runs faster (direct binary). If htslib install is hard on your cluster, fall back to Method 2—but I recommend pushing for it (NCBI likely has it via modules).
If you share code snippets from your SAM exporter, I can tailor the integration!

#endif
