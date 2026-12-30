/* sa.common.h
 * Declarations common to code for GPU and CPU
 *
 */

#ifndef SA_COMMON_H
#define SA_COMMON_H

/* Bits of CW.nam, HIT.chrom, SEEDMATCH.read, SEEDMATCH.target
 *   the sequence index is shifted by CW_SHIFT
 *   for a read, the sequence index is (index in readDict) << 1 | (0x1 for the second read of a pair)
 */
#define CW_STRAND 0x1   /* minus word */
#define CW_SHORT  0x2   /* short target, searched with short seeds */
#define CW_SHIFT  2

typedef struct codeWordsStruct {
  unsigned int seed ; /* 32 bits = 16 bases, 2 bits per base */
  unsigned int nam ; /* sequence index << CW_SHIFT | CW_SHORT | CW_STRAND */
  unsigned int pos ;  /* bio coordinate of first letter of seed */
  unsigned int intron ;
} __attribute__((aligned(16))) CW ;


typedef struct hitStruct {
  unsigned int read ;  /* index in readDict << 1 | (0x1 for the second read of a pair) */
  unsigned int chrom ; /* index in chromDict << CW_SHIFT | CW_SHORT | CW_STRAND */
  unsigned int a1 ;  /* bio coordinates on chrom (base 1) */
  unsigned int x1 ;  /* bio coordinate on read */
} __attribute__((aligned(16))) HIT ;


typedef struct seedMatchStruct {
  unsigned int readSeed ;    /* place holder, set to zero */
  unsigned int read ;        /* sequence index << CW_SHIFT | CW_STRAND */
  unsigned int x1 ;          /* bio coordinate of first letter of seed in read */
  unsigned int readFlags ;   /* copied from read index */
  
  unsigned int targetSeed ;  /* place holder, set to zero */
  unsigned int target ;      /* index in pp->bbG.dict << CW_SHIFT | CW_SHORT | CW_STRAND */
  unsigned int a1 ;          /* bio coordinate of first letter of seed in target */
  unsigned int targetFlags ; /* copied from target index */
} __attribute__((aligned(32))) SEEDMATCH ;

#endif /* SA_COMMON_H */
