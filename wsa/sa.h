/*
 * sortalign : RNA aligner

 * Created April 18, 2025
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH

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

#ifndef SA_H_DEF
#define SA_H_DEF
/*
  #define ARRAY_CHECK
  #define MALLOC_CHECK
*/
/* Examples:  sortalign -h */

/* edit the version only if you edit the way the index is constructed */ 
#define INDEXVERSION "2026_12_30b"

/***********************************************************************************/

#define NAGENTS 40
#define NBLOCKS 40

/***********************************************************************************/

#include "ac.h"
#include "channel.h"
#include <dirent.h>
#include <zlib.h>
#include <stdatomic.h>
#include "../wsra/sra_read.h"
#include "sa.parse.h"
#include "peaks.h"
#include "wig.h"
#include "scratch.h"
#include "sa.common.h"

#define ERRMAXMAX 1000000

/* Short reads, i.e. micro-RNAs, see section 13 of magic2_architecture.tex */
#define SHORTSEEDLENGTH 9           /* seed length of the short targets */
#define SMALLCLASSMAX (0x1 << 23)   /* 8 Mb, a target class, except G, is small if its cumulated length does not exceed this limit */
#define SMALLCLASSCOPIES 10         /* in a small class, a repeated seed is never masked, we keep its first copies */
#define SHORTTARGETMAX (0x1 << 23)  /* 8 Mb, max cumulated length of the short targets, fatal above */
#define SHORTREADLENGTH 30          /* the short-read mode is set if more than SHORTREADPERCENT */
#define SHORTREADPERCENT 30         /* percent of the clipped reads are shorter than SHORTREADLENGTH */
#define SHORTREADMIN 12             /* shorter reads are adaptor dimers, they are never aligned */
#define ISSHORTCLASS(_tc) ((_tc) >= 'a' && (_tc) <= 'z')  /* short targets are declared with a lower-case class */

typedef struct nodeStruct { double x ; CHAN *cx, *cy, *cu, *cv, *done ; int k ; } NODE ;

typedef enum {FASTA=1, FASTA2, FASTQ, FASTQ2, FASTC, RAW, SRA,INTRONS, GFF} DnaFormat ;
typedef struct targetClassStruct {
  char targetClass ; /* single char a-z, A-Z */
  int priority ;
  DnaFormat format ;
  const char *fileName ;
  Array cws ;
  BOOL hasBonus ;    /* bonus=<int> is specified in column 3 of the tConfig file */
  int bonus ;        /* class bonus, in units of errCost */
  long int size ;    /* number of bases in this target file */
} TC ;
		  
typedef struct runClassStruct {
  int run ;   /* index in pp->runDict */
  BOOL pairedEnd ;
  DnaFormat format ;
  int jump5r1, jump5r2 ; /* jump bases at the 5prime end of read1 and read2, --jump5read1 or jump5read1= in the -I file */
  const char *fileName1 ;
  const char *fileName2 ;
  BOOL isFirstFile ;  /* the first block of the first file of a run is the pilot block of this run */
  atomic_int lane ;
  atomic_int laneDone ;
  ACEOUT aoSam ;
} RC ;

typedef struct aStruct {
  unsigned char a1L[32];
  unsigned char a1R[32];
  unsigned char a2L[32];
  unsigned char a2R[32];
} ADAPTORS ;

typedef struct runParamStruct {  /* one per run, imposed by the user or fixed by the pilot block, see saRunParWait */
  BOOL isSet ;                   /* fixed, all the blocks of the run may proceed */
  BOOL userAdaptors ;            /* adaptors are imposed by the user */
  ADAPTORS adaptors ;
  int isRna ;                    /* 2: user defined RNA, -2: user defined DNA, 1: autodefined RNA, -1 autodefined DNA, 0: not yet known */
  BOOL isWorm ;                  /* --species worm or species=worm in the -I file: search the trans-spliced leaders */
  int errCost ;
  int strand ;                   /* imposed by the user, 1: forward, -1: reverse, 2: unstranded, 0: not specified */
  BOOL shortMode ;
  int minAli[2], minScore[2] ;   /* 0: long targets, 1: short targets. On the short targets, and in shortMode, see saShortMinAli */
  int minLength ;                /* only used in shortMode, minimal length of a clipped read */
} RUNPAR ;


#define SLMAX 1000
#define LETTERMAX 1000
#define OVERHANGMAX 600   /* 4*30*5  overhang: 32 bases max, starting on base atgc, 5 counts natgc per position */

static const unsigned char natgc[256] = {
  [A_] = 1,
  [T_] = 2,
  [G_] = 3,
  [C_] = 4
  /* all other 252 entries default to 0 == NATGC_N  */
} ;

typedef struct PSDstruct {
  int run ;   /* index in p.runDict */
  int nFiles ;
  long int nBase1, nBase2 ;
  long int nClippedBase1, nClippedBase2 ;
  long int nPairs, nReads ;
  Array lengthDistribution ;
  Array clippedLengthDistribution ;
  int minReadLength, maxReadLength ;
  int minAli ;
  long int lowEntropy, tooShort ;
  long int lowEntropyBases, tooShortBases ;
  long int letterProfile1[5 * LETTERMAX] ;
  long int letterProfile2[5 * LETTERMAX] ;
  long int clippedLetterProfile1[5 * LETTERMAX] ;
  long int clippedLetterProfile2[5 * LETTERMAX] ;
  long int aligned_letterProfile1[5 * LETTERMAX] ;
  long int aligned_letterProfile2[5 * LETTERMAX] ;
  long int NATGC[5] ;
  long int aligned_NATGC[5] ;
  long int nClippedAdaptor1L ;
  long int nClippedAdaptor2L ;
  long int nClippedAdaptor1R ;
  long int nClippedAdaptor2R ;
} PSD ;

typedef struct runStatStruct {
  AC_HANDLE h ;
  PSD p ;
  long int nCompatiblePairs, nIncompatiblePairs, n2ChromsPairs, nOrphans, nCirclePairs ;
  long int nPairsAligned, nBaseAligned1, nBaseAligned2 ;
  long int cds, utr, intronic, intergenic ;
  long int nComplexReads ;
  long int nPartialReads ;
  long int nMultiAligned[11] ;
  long int nReadsAlignedPerTargetClass[256] ;
  long int nBasesAlignedPerTargetClass[256] ;
  long int nPerfectReads ;
  long int nAlignments ;
  long int nClippedPolyA ;
  long int nClippedPolyT ;
  long int nClippedSL ;
  long int nTello[12] ;
  long int nTelloRead ;
  long int SlRead ;
  long int nClippedSls[SLMAX] ;
  long int nrSupportedIntrons[5] ;
  long int nrIntronSupports[4] ;
  long int gt_ag_Support ;
  long int ct_ac_Support ;
  float intronStranding ;
  long int wiggleCumul ; /* in million bases */
  long int wiggleLCumul ; /* in million bases */
  long int wiggleRCumul ; /* in million bases */
  Array insertLengthDistribution ;
  Array alignedLengthDistribution ;
  Array shortAligned ;  /* long int, reads aligned on the short targets, per read length */
  Array mirrorAligned ; /* long int, reads aligned on their mirrors, per read length */
  CST cst ;
  ADAPTORS adaptors ;
  long int nN, nErr, nMID ;
  int accessibleLength5kb ;
  int accessibleLength8kb ;
  long int overhangL1 [OVERHANGMAX] ; /* read 1 left overhang  */
  long int overhangL2 [OVERHANGMAX] ; /* read 2 left overhang */
  
  long int overhangR1 [OVERHANGMAX] ; /* read 1 right overhang  */
  long int overhangR2 [OVERHANGMAX] ; /* read 2 right overhang */
  
  long int RF[256], RR[256] ; /* number of reads aligned per target_class on Forward/Reverse strand */
  long int BF[256], BR[256] ; /* number of bases aligned per target_class on Forward/Reverse strand */
  Array errors ;  /* substitutions, insertions, deletions counts */
  Array confirmedPolyAs ;
  Array confirmedSLs ;
  Array confirmedIntrons ;
  Array doubleIntrons ;
  /* coverage of long transcripts ? */
  int bestShift ; double bestUv ;
} RunSTAT ;
		  
typedef struct bStruct {
  AC_HANDLE h ;
  int run, lane, readerAgent ;
  RC rc ;
  DICT *dict, *errDict ;
  mytime_t start, stop ;
  int gpu ;
  int errCost ;
  SAPARSE *saParse ;
  BOOL sraStreaming ;   /* saParse buffer created and freed by sra C++ code */
  Array dnaRecords ;
  BigArray dnaCoords ;   /* offSets of the dna in the globalDna array */
  Array dnas ;           /* Array of const char Arrays */
  Array dnasR ;          /* Their reverse complement, only computed for the genome */
  Array quals ;
  Array dnaOffsets, dnaLengths ;  /* used by torch target index */
  BigArray globalDna ;   /* concatenation of all sequence DNAs separated by blocks of nnn */
  BigArray globalDnaR ;  /* concatenation of all reverse sequences, in the same order */
  BigArray msps ;        /* BigArray of seedmatches */
  BigArray hits ;        /* BigArray of read<->genome hits */
  BigArray *cwsN ;       /* BigArray of codeWords */
  BigArray cwsShort ;    /* BigArray of codeWords, SHORTSEEDLENGTH seeds of the short targets or of the reads */
  BigArray cwsMirror ;   /* BigArray of codeWords, SHORTSEEDLENGTH seeds of the mirrors of the short targets */
  BigArray *cwsU ;       /* BigArray of unique codeWords */
  BigArray *cwsP ;       /* BigArray of offsets of cwsU in cwsN */
  long unsigned nPairs ;
  long unsigned int lastBigSeq ;  /* index of the first short target in dnas, all long targets are before, equals arrayMax (dnas) if there is no short target */
  long unsigned int nSeqs ;  /* number of sequences in bloc */
  long unsigned int length ; /* cumulated number of bases */
  long unsigned int nerr ;   /* cumulated number of errors */
  long unsigned int nAli ;   /* cumulated number of alignments */
  long unsigned int aliDx ;  /* cumulated aligned read length */
  long unsigned int aliDa ;  /* cumulated genome coverage */

  unsigned char *r1Buffer ;      /* R1 reads, or single-file buffer      */
  size_t         r1BufferSize ;
  unsigned char *r2Buffer ;      /* R2 reads, NULL in single-file mode   */
  size_t         r2BufferSize ;

  char *gzBuffer ;
  mysize_t gzBufferSize ;
  void *gpu_idx ;

  /*   BitSet isAligned ; */
  BigArray sms ;    /* seed matches, possibly computed on GPU */
  BigArray aligns ; /* final alignments */  
  RunSTAT runStat ;
  Array cpuStats ;
  Array errors ;
  Array wiggles ;
  Array wigglesL ;
  Array wigglesR ;
  Array wigglesP ;
  Array wigglesNU ;
  BigArray intronHits ;
  BOOL isGenome ;
  BOOL isPilot ;      /* this block fixes the parameters of its run */
  BOOL isWorm ;       /* search the trans-spliced leaders */
  BOOL isRunRepeated ;
  BOOL lostReadNaming ;  /* identical reads are merged and renamed zz.<lane>.<number>#<multiplicity> */
  BOOL shortMode ;       /* short-read library, chosen by the pilot block, see saRunParShort */
  int minScore[2] ;  /* 0: long targets, 1: short targets */
  struct pilotStruct *pilot ;   /* the reads of the pilot block, before they are clipped, selected and merged */
  BOOL redoPilot ;              /* the parameters of the run differ from those used by the pilot block, code and align it again */
  long int nShortDropped ;      /* reads of the pilot block already dropped because they are shorter than minLength */
  int isRna ; /* 2: user defined RNA, -2: user defined DNA, 1: autodefined RNA, -1 autodefined DNA */

  Array confirmedPolyAs ;
  Array confirmedSLs ;
  Array confirmedIntrons ;
  Array doubleIntrons ;
  Array multiplicity ;
  DICT *shortSets ;       /* sets of short targets matched by the reads, see saShortCount */
  Array shortSetCounts ;  /* long int, number of reads matching each set */
  Array unaligned ;       /* BigArray, UNALIGNEDPARTS parts, unaligned short reads, see saUnalignedCollect */

  int step, skips0, skips1, skips2, skips3, skips4, skipsFound, skipsNotFound ;
  long int genomeLength ;
  long int nSLsSupport ;
  long int nPolyASupport ;
  long int nIntronSupportPlus ;
  long int nIntronSupportMinus ;    
  vTXT txt1, txt2 ; /* a pair of reusable txt buffer */ 
} BB ;  

typedef struct pStruct {
  AC_HANDLE h ;
  AC_HANDLE bamHandle ;
  BOOL debug, debugP ;
  BOOL gzi, gzo ;
  BOOL createIndex ;
  BOOL noJump ;
  BOOL full ;
  BOOL align ;
  BOOL createLongRnasIndex ; /* to be removed */
  BOOL justStats ;
  BOOL wiggle ;
  BOOL wiggleEnds ;
  BOOL introns ;
  BOOL peaks ;
  BOOL snps ;
  BOOL ignoreIntronSeeds ;
  BOOL isWorm ;
  BOOL useScratch ;
  BOOL mirror ;              /* --mirror, align the short reads on the mirrors of the short targets, default off */
  const char *runName ;
  const char *inFileName ;
  const char *inConfigFileName ;
  const char *outFileName ;
  const char *indexName ;
  const char *tFileName ;
  const char *tConfigFileName ;
  const char *tFileBinaryCwsName ;
  const char *tFileBinaryCwsShortName ;
  const char *tFileBinaryCwsMirrorName ;
  const char *tFileBinaryCwsUName ;
  const char *tFileBinaryCwsPName ;
  const char *tFileBinaryDnaName ;
  const char *tFileBinaryDnaRName ;
  const char *tFileBinaryIdsName ;
  const char *tFileBinaryCoordsName ;

  Array SLs ;
  const char *rawAdaptor1R, *rawAdaptor2R ;
  ADAPTORS adaptors ;
  /* Agents:
     R read parser
     G genome parser
     L load regulator,
     C code words,
     S sort words,
     M match words
     O order hits
     A align in detail
     E export ali
  */
  CHAN *fpChan ; /* RC, Run Config -> readParser */
  CHAN *npChan ; /* int, number of BB emitted for each inFile */
  CHAN *gmChan ; /* Genome is ready, signals the Matcher */
  CHAN *plChan ; /* Parser sends a BB to the load regulator */
  CHAN *lcChan ; /* Load regulator sends a BB to the word Coder */
  CHAN *csChan ; /* Coder sends words to the Sorter */
  CHAN *smChan ; /* Sorter sends words to the Matcher */
  CHAN *moChan ; /* Matcher needs seeds to be Ordered */
  CHAN *oaChan ; /* Ordered matches  sent to the Aligner */
  CHAN *aeChan ; /* Aligner results to be Exported */
  CHAN *doneChan ; /* return to main program */
  CHAN *wwChan ; /* Wiggler */
  CHAN *wwDoneChan ; /* Wiggler */


  BB bbG ;  /* genome or genes target */
  Array tArray ;
  Array runStats ;
  Array runLanes ;
  Array geneCoords ;  /* gene coordinates */
  Array geneBoxes ;  /* Array of Arrays of gene boxes per chrom */
  Array geneCounts ; /* expression counts per chromosomes */
  BigArray knownIntrons ;
  Array wiggles ;
  Array wiggleCumuls ;
  Array wigglesL ;
  Array wiggleLCumuls ;
  Array wigglesR ;
  Array wiggleRCumuls ;
  Array wigglesP ;
  Array wigglesNU ;
  Array scratches ;
  Array scratchesL ;
  Array scratchesR ;
  Array scratchesP ;
  Array scratchesNU ;
  Array unalignedScratches ; /* SCR, one per run, unaligned short reads */
  Array shortSets ;          /* DICT*, one per run, see sa.small.c */
  Array shortSetCounts ;     /* Array of long int, one per run */
  Array shortTargetLengths ; /* int, the genome is released before the counts are exported */
  KEYSET shortRunDone ;      /* the counts of this run are already exported */
  Array csts ;
  Array cdss ;
  Array utrs ;
  Array intronics ;
  Array intergenics ;
  Array confirmedPolyAs ;
  Array confirmedSLs ;
  Array confirmedIntrons ;
  Array doubleIntrons ;
  Array geneExons ;    /* GBX, cumulates the exons of all the annotation files while creating the index */
  Array longRnas ;    /* to be removed */
  long int nrIntronSupports[4] ;
  BOOL fasta, fastq, fastc, raw, solid, sra, sraCaching, sraDownload, split_pairs, interleaved ;
  BOOL sam, bam, hitsFormat, tabular, blink ;
  BOOL bigWig, wigBF, wigAZ, noWig ;
  BOOL exportSamSequence, exportSamQuality, qualityFactors ;
  int strand ;  /* --strand, 1: forward, -1: reverse, 2: unstranded, 0: computed at the end of each run, see saRunStrand */
  BOOL isDna, isRna ;
  int bonus[256] ;        /* class bonus, in units of errCost, chosen while creating the index, then read in IDX/tConfig */
  BOOL smallClass[256] ;  /* TRUE if the class is small, only used while creating the index */
  unsigned char *targetClasses ; /* class of each target, indexed by chrom >> 1, avoids a search in bbG.dict during the alignment */
  DICT *runDict ;
  DICT *targetClassDict ;
  DICT *geneDict ;
  DICT *longRnasDict ;    /* to be removed */
  DICT *mrnaDict ;
  DICT *wiggleFileDict ;
  const char *method ;
  int run ;
  int nFiles ;  /* number of input sequence files */
  int agent ;   /* instance of the agent */
  int nIndex ;  /* number of parallel target indexes */
  int nBlocks ;
  int blocMaxBases ; /* max number of bases read as one bloc */
  int iStep ;        /* default 2, take a read seed every iStep */
  int tStep ;        /* default 3, take a target seed every tStep */
  int maxTargetRepeats ;
  int tMaxTargetRepeats ;
  int seedLength ;
  int maxIntron ;
  int blinkLn ;
  int BMAX ; /* max number of bases in a block, default 200M */
  int userErrCost, errCost ;
  int errMax ;       /* (--align case) max number of errors in seed extension */
  int minScore, minAli, minAliPerCent ;
  int shortMinAli ;  /* --shortMinAli, minimal length and score on the short targets, 0: see saShortMinAli */
  int minLength, minEntropy ;
  int userMinLength ; /* --minReadLength, in short-read mode it may be shorter than the seeds */
  int errRateMax ;       /* (--align case) max number of errors in seed extension */
  int OVLN ;
  int jump5read1, jump5read2 ;
  int gpu ;
#ifdef USE_TORCH
#define MAX_GPU 4
  void           *torch ;
  void           *torchDev[MAX_GPU] ;
  pthread_mutex_t torchMutex[MAX_GPU] ;
  int             nGpu ;
  atomic_int      torchNext ;
#else
  void *torch ;
#endif
  float maxSraGb ; /* max number of Gigabases in each SRA download, 0 : no max */
  BOOL sraOutFormatPE ; /* default: 4 lines per pair (>id1, atgc, >id2. atgc */
  BOOL deduplicate ;
  long int wiggleCumul ; /* in million bases */
  long int cds, utr, intronic, intergenic ;
  BOOL splice ;
  BOOL keepReadNames ;
  long int nRawReads, nRawBases, genomeLength ;
  long int longLength, shortLength ; /* cumulated lengths of the long and short targets */
  int min_peak_coverage ;
  int wiggle_step ;
  int wigBMAX ; /* technical tuning, do not modify */
  float *runStranding ;
} PP ;

/* patch2: add after the SEEDMATCH struct in sa.h */
/* place this block just before the #endif of JUNKINCOMMON, or after */
/* the closing brace of seedMatchStruct                              */

#ifdef USE_TORCH7bold
typedef struct torchMatchStruct {
  unsigned int read ;        /* read CW nam  (ia<<1 | strand_bit) */
  unsigned int x1 ;          /* read CW pos  (1-based)            */
  unsigned int target ;      /* genome CW nam                     */
  unsigned int a1 ;          /* genome CW pos (1-based)           */
  unsigned int targetFlags ; /* genome CW flags                   */
} TORCHMATCH ;           /* 20 bytes, no padding              */
#endif

typedef struct nupStruct {
  BigArray cwsU, cwsP, cwsN ;
} NUP ;

typedef struct countChromStruct {
  float weight ;
  int seeds, chrom ;
  int seed1, seed2, seed4, seed8, seed16, seed32 ;
  int i1, i2, x1, x2 ;
  unsigned int a1 ;  /* bio coordinates on chrom (base 1) */
  unsigned int a2 ;  /* bio coordinate on read */
}  __attribute__((aligned(32))) COUNTCHROM ;

typedef struct alignStruct {
  int read ;
  int targetClass ;
  int chrom ;
  int a0, x0 ;  /* coordinate of the hit before extension */
  int a1, a2 ;  /* bio position in chrom, a1 > a2 on minus strand */
  int x1, x2 ;  /* bio position in read, x1 < x2 always */
  int chain, chainX1, chainX2, chainA1, chainA2 ;
  int id, previous, next ;
  int ali, chainAli, score, chainScore ;
  unsigned int mateChrom, mateA1, mateA2 ;
  unsigned int pairScore, pairLength ;
  int nN, nErr, nMID, chainErr, chainMID ;
  int nTargetRepeats ;
  int nChains ;
  int readLength ;
  int leftClip, rightClip ;
  int pA ;
  int errShort, errLong ; /* bb->dict */
  int leftOverhang, rightOverhang ; /* bb->dict */
  int donor, acceptor ;
  Array errors ;
} __attribute__((aligned(32))) ALIGN ;

typedef struct alignWalkStruct { /* exact description of an alignment, see saAlignWalk in sa.tabular.c */
  int x1, x2 ;  /* first and last aligned base of the read, x1 <= x2 */
  int a1, a2 ;  /* corresponding positions on the target, a1 > a2 on minus strand */
  int nMatch, nSub, nIns, nDel ; /* number of bases */
} ALIGNWALK ;

typedef struct geneBoxStruct {
  int chrom ;
  int a1, a2 ; 
  int gene ; /* index in pp->geneDict */
  int mrna ;
  int flag ;
  int strand ;
  int friends ;
} __attribute__((aligned(32))) GBX ;
		  
typedef struct geneStruct {
  int chrom ;
  int a1, a2 ; 
  int gene ; /* index in pp->geneDict */
} __attribute__((aligned(16))) GENE ;
		  
typedef struct intronStruct {
  int run ;
  int chrom ;
  int n, nR, a1, a2 ;
  int chromLength ;
  char feet[6] ;
} __attribute__((aligned(32))) INTRON ;
		  
typedef struct intronHitStruct {
  int read ;
  int chrom ;
  int x1, x2, a1, a2 ;
} __attribute__((aligned(32))) INTRONHIT ;
		  
typedef struct doubleIntronStruct {
  int run ;
  int chrom ;
  int n, nR, a1, a2, b1, b2 ;
  int chromLength ;
  char feet1[6] ;
  char feet2[6] ;
} __attribute__((aligned(32))) DOUBLEINTRON ;

typedef struct polyAStruct {
  int chrom ;  /* chrom indicates the strand */
  int run ;
  int a1 ; /* first A in the orientation of the chrom */
  int n ;
} __attribute__((aligned(32))) POLYA ;

typedef struct SLsStruct {
  int chrom ;  /* chrom indicates the strand */
  int run ; /* run << 4 | SLnumber (0..14 always < 15) */
  int a1 ; /* first A in the orientation of the chrom */
  int n ;
} __attribute__((aligned(32))) SLS ;

typedef struct cpuStatStruct {
  char nam[32] ;
  int agent ;
  int nB ; /* blocs treated */
  long int n ;
  clock_t tA ; /* time time active */
} CpuSTAT ;

typedef struct wigPosStruct {
  unsigned int pos, ln ;
  long int weight ;   /* 720 * read multiplicity / target repeats */
} __attribute__((aligned(16))) WSEG ;


typedef struct geneCountsStruct {
  float zero_index, low_index, cross_over_index ;
  int Genes_touched  ;
  int Genes_with_index  ;
  int Genes_with_index_over_10  ;
  int Genes_with_index_over_12  ;
  int Genes_with_index_over_15 ;
  int Genes_with_index_over_18  ;
  float Mb_aligned, Mb_in_genes, Mb_in_genes_with_GeneId_minus_high_genes, Mb_in_high_genes, Intergenic, Intergenic_density ;
} GeneCounts ;

#define step1 256
#define step2 512
#define step3 1024
#define step4 4096
/* was 256 1024 4096 16384 */

#define NTARGETREPEATBITS 5
#define NSHIFTEDTARGETREPEATBITS 8

#define mstep1 255
#define mstep2 510
#define mstep3 1020
#define mstep4 4080
/* was 255 1020 4080 16320 */

#include <pthread.h>
#include <time.h>

typedef struct timespec TMS ;

/**************************************************************/

/* sa.main.c */
void saUsage (char *message, int argc, const char **argv) ; 
void saCpuStatRegister (const char *nam, int agent, Array cpuStats, clock_t t1, clock_t t2, long int n) ;
long int saGetPairHits (const PP *pp, BB *bb, long int kk0) ;

/* sa.config.c */
void saConfigIsIndexAccessible (PP *pp) ;
void saConfigIsOutDirWritable (PP *pp) ;
int saConfigCheckTargetIndex (PP *pp) ; 
long int saIndexCountGBX (PP *pp, const char *fNam) ;
Array saConfigGetRuns (PP *pp, Array runStats, int *nRunsToDop) ;
BOOL saSanitizeRunName (const char *nam) ;
BOOL saSanitizeDirName (const char *nam) ;
void saConfigCleanIndexDir (PP *pp) ;

/* Run parameters: adaptors, isRna, errCost, minAli
 * isRna: >=0: favor introns, search polyAs, export gene expression
 *        <0: none of the above, disfavor deletions.
 */
int saStrandFromName (const char *nam) ;                 /* forward: 1, reverse: -1, unstranded: 2, otherwise 0 */
int saRunStrand (const PP *pp, int run) ;               /* 1: forward, -1: reverse, 0: unstranded or not known */
void saRunParInit (Array users) ;                 /* register the choices of the user, one RUNPAR per run */
void saRunParWait (BB *bb, RUNPAR *rp) ;          /* the pilot block proceeds, the other blocks wait for its choices */
void saRunParPublish (BB *bb, RUNPAR *rp) ;       /* called once by the pilot, releases the other blocks */
void saRunParShort (const PP *pp, RUNPAR *rp) ;   /* called by the pilot of a short-read library, sets shortMode, errCost, minAli, minScore */
int saShortMinAli (const PP *pp, int ln, BOOL isShort) ; /* limit on a short target, or in a short-read library, for a read of length ln */
int saMinEntropy (const PP *pp, int minAli, int ln) ;      /* limit on the entropy of the aligned part of a read of length ln */
int saReadMinEntropy (const PP *pp, int minAli, int ln) ;  /* limit on the entropy of the whole read */
void saPilotLimits (const PP *pp, BB *bb, RUNPAR *rp, long int *nBasesp, long int *nErrp) ; /* sets minAli, minScore, counts the significant alignments */
BOOL saRunParGet (int run, RUNPAR *rp) ;          /* never waits, returns TRUE if the parameters are fixed */
void saRunParDestroy (void) ;

/* sa.gff.c */
long int saGffParser (PP *pp, TC *tc) ;
void saGffBinaryParser (PP *pp) ;
long int saIntronParser (PP *pp, TC *tc) ; 

/* sa.sort.c */
int saSort (BigArray aa, int type) ; /* return usedGPU */
/* sa.gpusort.c */


/* sa.sam.c */
int saSamExport (ACEOUT ao, ACEOUT aoe, const PP *pp, BB *bb) ;       
ACEOUT saSamCreateFile (const PP *pp, BB *bb, BOOL isError, AC_HANDLE h) ; 

/* sa.introns.c */
void saIntronsOptimize (BB *bb, ALIGN *vp, ALIGN *wp, Array dna, Array dnaG)  ; 
void saPolyAsCumulate (RunSTAT *rc, BB *bb) ;
void saPolyAsExport (PP *pp, int run) ;
void saSLsCumulate (RunSTAT *rc, BB *bb) ;
void saSLsExport (PP *pp, int run) ;
void saIntronsCumulate (RunSTAT *rc, BB *bb) ;
void saIntronsExport (PP *pp, int run) ;
void saDoubleIntronsCumulate (RunSTAT *rc, BB *bb) ;
void saDoubleIntronsExport (PP *pp, int run) ;

int saSupportedIntrons (const PP *pp, int run) ;


/* sa.targetIndex.c */
Array saTargetParseConfig (PP *pp) ;
void saTargetIndexCreate (PP *pp) ;
void saTargetClassBonusRead (PP *pp) ;
void saTargetIndexGenomeParser (const void *vp) ;
void saDictMapRead (DICT *dict, const char *fNam) ;
void saDictMapWrite (DICT *dict, const char *fNam) ;

/* sa.seeds.c */
int saCodeIntronSeeds (PP *pp, BB *bbG) ;
BOOL saCodeSequenceSeeds (const PP *pp, BB *bb, int step) ;
void saCodeShortSeeds (const PP *pp, BB *bb) ;
BOOL saIsShortRun (const PP *pp, BB *bb, ADAPTORS *adaptors) ;
void saPilotSave (BB *bb) ;
void saPilotRestore (BB *bb) ;
  
/* sa.sequenceParser.c */
void saSequenceParse (const PP *pp, RC *rc) ;
void saSequenceParseTarget (const PP *pp, TC *tc, BB *bb, int isLast) ;
int saSequenceParseSraDownload (PP *pp, const char *sraID) ;
void saParseGzBuffer (const PP *pp, BB *bb) ;
void saSequenceDeduplicate (const PP *pp, BB *bb) ;
void globalDnaCreate (BB *bb) ;
int otherSequenceParser (const PP *pp, RC *rc, TC *tc, BB *bb, int isGenome) ;
int sraSequenceParser (const PP *pp, RC *rc, TC *tc, BB *bb, int isGenome) ;

/* sa.parse.c */
void saParse (const PP *pp, RC *rc) ;
void saScan (const PP *pp, BB *bb) ;
int saParseSraDownload (PP *pp, const char *sraID) ;

  
/* sa.small.c */
void saShortCount (const PP *pp, BB *bb) ;        /* called by wholeWork */
void saUnalignedCollect (const PP *pp, BB *bb) ;  /* called by wholeWork */
void saShortInit (PP *pp) ;                       /* these functions are only called by the main thread */
void saShortCumulate (PP *pp, BB *bb) ;
void saShortExport (PP *pp, int run) ;

/* sa.wiggle */
void saWiggleInit (PP *pp, int nAgents) ;
void saWiggleCumulate (const PP *pp, BB *bb) ;
GeneCounts saWiggleExport (PP *pp) ;

/* sa.tabular */
int saAlignWalk (const PP *pp, BB *bb, ALIGN *ap, int n, ALIGNWALK *wp, vTXT btop, vTXT cigar) ;
ACEOUT saTabularCreateFile (const PP *pp, int run, AC_HANDLE h) ;
void saExportTabular (ACEOUT ao, const PP *pp, BB *bb) ;

/* sa.stats */
void saRunStatExport (const PP *pp, int run, GeneCounts gcs) ;
void saCpuStatExport (const PP *pp, Array stats) ;
void s2gSamStatsExports (const PP *pp, Array runStats) ;
void saCpuStatCumulate (Array aa, Array a) ;
void saRunStatsCumulate (int run, PP *pp, BB *bb) ;
BOOL saReadAdaptors (ADAPTORS *adaptors, RunSTAT *up, BOOL coded) ;
  
/* sa.align */
void saAlign (const void *vp) ;
void saAlignDo (const PP *pp, BB *bb) ;
int saAlignOrder (const void *va, const void *vb) ;
BOOL pushErrorsLeftRight (Array errors, Array dna, Array dnaG, BOOL left) ;
#define pushErrorsLeft(errors_,dna_,dnaG_)  pushErrorsLeftRight(errors_,dna_,dnaG_,TRUE)
#define pushErrorsRight(errors_,dna_,dnaG_) pushErrorsLeftRight(errors_,dna_,dnaG_,FALSE)

/* sa.utils */
int saBestNumactlNode (int *maxThreadsp) ;
int get_number_of_cpus (void) ;
int get_number_of_cpus_per_node (void) ;

/* sa.help */
void saHelp (void) ;
void saDevHelp (void) ;

/* sa.tests */
void saCreateRandomGenome (PP *pp, int nMb) ;

#endif
/**************************************************************/
/**************************************************************/
/**************************************************************/
