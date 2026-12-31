/*
 * sa.sequenceParse.c

 * This module is part of the sortalign package
 * Created May 15, 2026

 * Authors: Danielle Thierry-Mieg, Jean Thierry-Mieg, Greg Boratyn, NCBI/NLM/NIH

 * This code is public.

 * This module downloads runs from the SRA sequence archives
 * And parses local sequence files in fasta/fastq format
 * into SraParse structures
 */

#include <unistd.h>    /* dup, STDIN_FILENO */
#include "sa.h"
#include <stdint.h>

/* download SRA runs as FASTA or FASTQ */
#define SRA_FASTA 0
#define SRA_FASTQ 1

/********************************************************************************************************************/
/*************************** encode SAPARSE into standard dna arrays ************************************************/
/********************************************************************************************************************/

/*  scan the saParse buffers, encode the dna, create virtual dna arrays */
static int saScanDnaEncode (BB *bb)
{
  Array dnas = bb->dnas ;
  //  SAPARSE *sap = bb->saParse ;
  int nn = 0 ;
  int ii, iMax = arrayMax (dnas) ;
  Array *dnap = iMax ? arrp (dnas, 0, Array) : 0 ;

  
  int minDnaLn = (0x1 << 30) ;
  int maxDnaLn = 0 ;
  
  for (ii = 0 ; ii < iMax ; ii++, dnap++)
    {
      if (! *dnap)
	continue ; 
      int n = arrayMax (*dnap) ;
      dnaEncodeArray (*dnap) ;
      int n2 = ustrlen (arrp (*dnap, 0, unsigned char)) ;
      if (n2 < n)
	{
	  messcrash ("Wrong character at position %d in dna sequence\n"
		     , n2
		     ) ;
	}
      minDnaLn = (n < minDnaLn ? n : minDnaLn) ;
      maxDnaLn = (n > maxDnaLn ? n : maxDnaLn) ;
      nn += n ;
    }

  bb->runStat.p.minReadLength = minDnaLn ;
  bb->runStat.p.maxReadLength = maxDnaLn ;
  
  return nn ;
} /* saScanDnaEncode */

/********************************************************************************************************************/
/* create virtual dna arrays pointing inside the dnaBuffer
 * to allow transparent usage of the standard acedb dna array libraries
 */

static Array saScanVirtualDnasArrayCreate (const PP *pp, BB *bb)
{
  SAPARSE *saParse = bb->saParse ;
  Array dnas ;
  int ii, iMax = saParse->nRecords ;

  Array dnaStructs  = arrayHandleCreate (iMax, struct ArrayStruct, bb->h) ;
  dnas  = arrayHandleCreate (iMax, Array, bb->h) ;
  for (ii = 0 ; ii < iMax ; ii++)
    {
      DnaRecord *r = arrp (bb->dnaRecords, ii, DnaRecord) ;
      unsigned char *cp = saParse->dnaBuffer + r->xDna ;
      int ln = r->dnaLn ;
      if (! ln) continue ;
      int jump5 = (ii & 0x1 ? bb->rc.jump5r2 : bb->rc.jump5r1) ;
      if (jump5)
	{
	  if (ln > jump5)
	    {
	      ln -= jump5 ;
	      for (int i = 0, j = jump5 ; i < ln ; i++, j++)
		cp[i] = cp [j] ;
	      memset (cp + ln, 0, jump5) ;
	    }
	  else
	    ln = 0 ;
	}
      if (ln)
	{
	  if ((uintptr_t)cp & 0xf)
	    messcrash ("dna = %d offset is not aligned on a 16 bytes boundary") ;			 
	  struct ArrayStruct *dnaStruct = arrayp (dnaStructs, ii, struct ArrayStruct) ;
	  virtualArrayStructFill (dnaStruct, cp,  ln, unsigned char) ;
	  array (dnas, ii, Array) = (Array) (dnaStruct) ;
	}
    }
  return dnas ;
} /* saScanVirtualArrayCreate */

/********************************************************************************************************************/
/******************************** sequence file parsing utilities ***************************************************/
/********************************************************************************************************************/
/* readScanId
 * Works on a local copy of a fraction of a user provided private BB buffer. Edit in place.
 * Expects to start on >, fasta, or @, fastc
 * Sets suffix (0, 1, 2) for paired end case
 * On return buf (or buf+1 if prefix) is the clean name for the pair stripping /1
 * Returns number of consumed char, including \n
 */
static int readScanId (unsigned char *buf, char prefix, int *suffixp, int *idLnp)
{
  unsigned char *cp = buf, *cq ;    
  int ln = 0, idLn = 0 ;
  
  if (prefix)
    {
      if (prefix != *cp)    /* cp should point to prefix '>' or '@' */
	{
	  messerror ("Wrong identifier prefix %s\n", cp) ;
	  return -1 ;
	}
      else
	cp++ ;    /* skip prefix */
    }
  cq = ustrchr (cp, '\n') ;
  if (cq)
    {
      *cq = 0 ;
      ln = cq - buf + 1 ;
      idLn = cq - cp ;
    }
  else
    {
      ln = ustrlen (buf) ;
      idLn = ln - 1 ;
    }
  
  if (suffixp)
    {
      int n = idLn ;
      *suffixp  = 0 ;
      if (n > 2)
	{
	  cq = cp + n - 2 ;
	  if ((*cq == '/' || *cq == '.' || *cq == ' ')  && (cq[1] == '1' || cq[1] == '2'))
	    {
	      *suffixp = cq[1] - '0' ;
	      *cq = 0 ;
	      idLn -= 2 ;
	    }
	}
    }
  /* clip on first space */
  cq = ustrchr (cp, ' ') ;
  if (cq) { *cq = 0 ; idLn = cq - cp ; }  
  *idLnp = idLn ;
  return ln ;
} /* readScanId */

/******************************************************************/
/* readScanQual
 * accept a full single line of fastq quality factors, preceded by its + identifier line
 * Returns number of consumed char, including \n
 *   *qBufp points to the first quality factor, *qLnp is their number
 */
static int readScanQual (unsigned char *buf, unsigned char **qBufp, int *qLnp)
{
  int ln1 = 0, ln2 = 0, qLn = 0 ;
  unsigned char *cq ;
  
  /* skip the quality identifier line */
  cq = ustrchr (buf, '\n') ;
  ln1 = cq ? (int)(cq - buf + 1) : ustrlen (buf) ;
  if (cq) *cq = 0 ;

  /* scan quality line */
  if (ln1)
    {
      cq = ustrchr (buf + ln1, '\n') ;
      if (cq)
	{
	  *cq = 0 ;
	  ln2 = cq - buf - ln1 + 1 ;
	  qLn = cq - (buf + ln1) ;
	}
      else
	{
	  ln2 = ustrlen (buf + ln1) ;
	  qLn = ln2 ;
	}
    }
  if (qLn > 0 && buf[ln1 + qLn - 1] == '\r')  /* dos file */
    buf[ln1 + --qLn] = 0 ;
  *qBufp = buf + ln1 ;
  *qLnp = qLn ;
  return ln1 + ln2 ;
} /* readScanQual */

/******************************************************************/
/* readScanDna
 * accept full lines untill terminal 0 or > or @ or, in fastq format, the + line which precedes the quality factors
 * Returns number of consumed char, including \n
 */
static int readScanDna (unsigned char *buf, int *dnaLnp)
{
  int ln = 0, dnaLn = 0 ;
  unsigned char *cp = buf - 1, *cq = buf ;

  while (*++cp)
    {
      ln++ ;
      switch ((int)*cp)
	{
	case 0: 
	case '@':
	case '>': if (cp[1]!='<')cp--;*cp = 0 ; goto done ; break ;
	case '+': cp-- ; *cp = 0 ; goto done ; break ;   /* fastq, stay in front of the + line */
	case '\r': break ;
	case '\n': break ;
	default: *cq++ = *cp ; break ;
	}
    }
 done:
  *cq = 0 ;
  ln = cp - buf + 1 ;
  dnaLn = cq - buf ;
  *dnaLnp = dnaLn ;
  return ln ;
} /* readScanDna */

/********************************************************************************************************************/

static int saRegisterId (BB *bb, unsigned char *cp, char prefix, Array idArray, int type, DnaFormat format)
{
  Array dnaRecords = bb->dnaRecords ; 
  int nR = arrayMax (dnaRecords) ;
  int suffix = 0 ;
  int ln = 0 ;
  int nn ;
  int k ;
  arrayp (dnaRecords, nR, DnaRecord) ;
  if (format == FASTC)
    { /* only called for type == 0 */
      nn = readScanId (cp, prefix, 0, &ln) ;
      dictAdd (bb->dict, (char *)(cp + 1), &k) ;
    }
  else
    {
      nn = readScanId (cp, prefix, bb->nPairs ? &suffix : 0, &ln) ;
      dictAdd (bb->dict, (char *)(cp + 1), &k) ;
      if (2 * k + type != nR)
	{
	  if (type)
	    messcrash ("Non matching identifiers in a pair %s and %s\n"
		       , dictName (bb->dict, k - 1)
		       , dictName (bb->dict, k)
		       ) ;
	  else
	    messcrash ("synchrony problem parsing identifiers %s\n", cp) ;
	}
      if (bb->nPairs)
	{
	  if (type == 0 && suffix != 1)
	    messcrash ("first identifier of a pair should end as \' 1\', or \'.1\' or \'/1\' : %s\n", cp) ;
	  if (type == 1 && suffix != 2)
	    messcrash ("second identifier of a pair should end as \' 2\', or \'.2\' or \'/2\' : %s\n", cp) ;
	}
    }
  return nn ;
} /* saRegisterId */

/********************************************************************************************************************/

static int saRegisterDna (BB *bb, unsigned char *cp, Array dnaArray, int type)
{
  Array dnaRecords = bb->dnaRecords ; 
  int nR = arrayMax (dnaRecords) ;
  DnaRecord *r  = arrayp (dnaRecords, nR - 1, DnaRecord) ;
  int ln = 0 ;
  
  int nn = readScanDna (cp, &ln) ;
  r->xDna = arrayMax (dnaArray) + 1 ;
  r->xDna += 15 ; r->xDna &= ~0xf ;  /* align on 16 bytes boundary */
  // int ln = ustrlen (cp) ;
  r->dnaLn = ln ;
  unsigned char *cq = arrayp (dnaArray, r->xDna + ln + 1, unsigned char) ;  /* make room */
  cq = arrp (dnaArray, r->xDna, unsigned char) ; 
  memcpy (cq, cp, ln + 1) ;

  bb->nSeqs++ ;
  bb->length += ln ;

  bb->runStat.p.nReads++ ;

  bb->runStat.p.nBase1 += type * ln ;
  bb->runStat.p.nBase2 += (1 - type) * ln ;

  return nn ;
} /* saRegisterDna */

/********************************************************************************************************************/

static int saRegisterQuality (BB *bb, unsigned char *cp, Array qualityArray)
{
  Array dnaRecords = bb->dnaRecords ; 
  int nR = arrayMax (dnaRecords) ;
  DnaRecord *r  = arrayp (dnaRecords, nR - 1, DnaRecord) ;
  int ln = 0 ;
  unsigned char *cr = 0 ;
  
  if (*cp != '+')
    messcrash ("Bad fastq format in read %d, a line starting with + is expected before the quality factors", nR/2) ;
  int nn = readScanQual (cp, &cr, &ln) ;
  if (ln != r->dnaLn)
    messcrash ("Bad fastq format in read %d, found %d bases but %d quality factors", nR/2, r->dnaLn, ln) ;

  if (qualityArray)  /* we may not need the qualities */
    {
      r->xQual = arrayMax (qualityArray) + 1 ;
      unsigned char *cq = arrayp (qualityArray, r->xQual + ln + 1, unsigned char) ;  /* make room */
      cq = arrp (qualityArray, r->xQual, unsigned char) ; 
      memcpy (cq, cr, ln) ; cq[ln] = 0 ;
    }
  return nn ;
} /* saRegisterQuality */

/********************************************************************************************************************/
/* parse the fasta/fastq buffers into SAPRSE format
 * the 2 buffers contain complete records and start on > or @
 */

static void saParseR12Buffers (const PP *pp, BB *bb)
{
  DnaFormat format = bb->rc.format ;
  unsigned char *buf1 = bb->r1Buffer ;
  unsigned char *buf2 = bb->r2Buffer ;
  SAPARSE *saParse = bb->saParse = halloc (sizeof(SAPARSE), bb->h) ;
  memset (saParse, 0, sizeof (SAPARSE)) ;
  
  if (! bb->r1Buffer) /* no buffer */
    return ;

  unsigned char prefix = '>' ;
  switch (format)
    {
    case FASTQ2:
    case FASTQ:
      prefix = '@' ;
      break ;
    default:
      break ;
    }

  /* we do not need to create baParse->records */
  int nn = (pp->BMAX)<<14 ;  /* estimate 64 bases per record */
  bb->dnaRecords = arrayHandleCreate (nn, DnaRecord, bb->h) ;
  Array idArray = 0 ; // arrayHandleCreate (32 * nn, unsigned char, bb->h) ;
  Array dnaArray = arrayHandleCreate (256 * nn, unsigned char, bb->h) ;
  Array qualityArray = 	(pp->exportSamQuality ? arrayHandleCreate (128 * nn, unsigned char, bb->h) : 0) ;

  unsigned char *cp1 = buf1 ;
  unsigned char *cp2 = buf2 ;
  if (buf2 || format == FASTA2 || format == FASTQ2)
    bb->nPairs = 1 ;
  array (bb->dnaRecords, 1, DnaRecord).xId = 0 ;
  while (*cp1 == prefix)
    {
      if (buf1)
	{
	  cp1 += saRegisterId (bb, cp1, prefix, idArray, 0, format) ; /* register id or read 1 */
	  cp1 += saRegisterDna (bb, cp1, dnaArray, 0) ; /* register dna of read 1 */
	  if (format == FASTC && *cp1 == '<')
	    {
	      array (bb->dnaRecords, arrayMax (bb->dnaRecords), DnaRecord).xId = 0 ;
	      bb->nPairs++ ; cp1++ ;
	      bb->runStat.p.nPairs++ ;
	      cp1 += saRegisterDna (bb, cp1, dnaArray, 1) ; /* register dna of read 1 */
	    }
	  else if (format == FASTC) /* single read, add an empty read 2, even if the file also contains pairs */
	    array (bb->dnaRecords, arrayMax (bb->dnaRecords), DnaRecord).xId = 0 ;
	  if (format == FASTQ || format == FASTQ2)
	    cp1 += saRegisterQuality (bb, cp1, qualityArray) ;      /* register quality of read 1 */
	}
      
      if (buf2)
	{
	  bb->nPairs++ ;
	  cp2 += saRegisterId (bb, cp2, prefix, idArray, 1, format) ; /* register id or read 2 */
	  cp2 += saRegisterDna (bb, cp2, dnaArray, 1) ; /* register dna of read 1 */
	  if (format == FASTQ)
	    cp2 += saRegisterQuality (bb, cp2, qualityArray) ;      /* register quality of read 2 */
	}

      if (*cp1 && (format == FASTA2 || format == FASTQ2))
	{
	  bb->nPairs++ ;
	  bb->runStat.p.nPairs++ ;
	  cp1 += saRegisterId (bb, cp1, prefix, idArray, 1, format) ; /* register id or read 2 */
	  cp1 += saRegisterDna (bb, cp1, dnaArray, 1) ; /* register dna of read 2 */
	  if (format == FASTQ2)
	    cp1 += saRegisterQuality (bb, cp1, qualityArray) ;      /* register quality of read 2 */
	}
      if (! bb->nPairs && format != FASTC)
	array (bb->dnaRecords, arrayMax (bb->dnaRecords), DnaRecord).xId = 0 ;
    }
  /* the whole buffer should have been parsed, never silently truncate a badly formatted file */
  while (*cp1 == '\n' || *cp1 == '\r' || *cp1 == ' ') cp1++ ;
  if (*cp1)
    messcrash ("Bad sequence format after read %d, an identifier line starting with %c is expected", arrayMax (bb->dnaRecords)/2 - 1, prefix) ;
  if (buf2 || format == FASTA2 || format == FASTQ2)
    bb->nPairs -= 1 ;
  saParse->nRecords = arrayMax (bb->dnaRecords) ;
  saParse->idBuffer = idArray ? arrayp (idArray, 0, unsigned char) : 0 ;
  saParse->dnaArray = dnaArray ;
  saParse->dnaBuffer = arrayp (dnaArray, 0, unsigned char) ;
  saParse->qualityBuffer = (qualityArray ? arrayp (qualityArray, 0, unsigned char) : 0) ;
} /* saParseR12Buffers */

/********************************************************************************************************************/
/*  scan the saParse buffers, encode the dna, create virtual dna arrays */
void saScan (const PP *pp, BB *bb)
{
  SAPARSE *saParse = bb->saParse ;
    
  bb->errors = arrayHandleCreate (256, int, bb->h) ;
  bb->txt1 = vtxtHandleCreate (bb->h) ;
  bb->txt2 = vtxtHandleCreate (bb->h) ;
  bb->length = 0 ;
  bb->runStat.p.lengthDistribution = arrayHandleCreate (1024, long int, bb->h) ;
  bb->runStat.insertLengthDistribution = arrayHandleCreate (1024, long int, bb->h) ;
  bb->nSeqs = 0 ;
  bb->errDict = dictHandleCreate (100000, bb->h) ;
  bb->cpuStats = arrayHandleCreate (128, CpuSTAT, bb->h) ;
  bb->dict = dictHandleCreate (10000, bb->h) ;
  
  if (saParse) /* created by sra_streaming */
    {
      
      int nn = saParse->nRecords ;
      if (nn)
	bb->dnaRecords = virtualArrayHandleCreate (saParse->records, nn, DnaRecord, bb->h) ;
    }
  else
    saParseR12Buffers (pp, bb) ;

  /* create dna virtual arrays to benefit from the acedb dna array library without calling malloc a zillion times */
  bb->dnas = saScanVirtualDnasArrayCreate (pp, bb) ;
  saScanDnaEncode (bb) ;
  return ;
} /* saScan */

/********************************************************************************************************************/
/******************************** sra streaming and caching  ********************************************************/
/********************************************************************************************************************/
/* may 20 2026
 *  f = gzopen ("gilname.gz", r)
 *  cp = gzread (f, 100Mega, buffer) ;
 *  cq = strrchr (cp, '>')
 *    if (!cq || cq == cp) continue reading intil EOF
 *    else { *(cq-1)=0; pass the cp buffer to a new agent which will decode the dna ;
 *    copy cq ... (n bytes)  to a new clean buffer and gzread in buffer+n
 *  gzclose() 
 * the general idea is that parsing big buffers is fast, while decoding them is slow
 * so in this way, even when facing a single large fasta/fastq file,
 * the pipeline will no longer be hanged on the parser
 */

static int saParseFastac (const PP *pp, RC *rc)
{
  AC_HANDLE h = ac_new_handle () ;
  BB b, *bb = 0 ;
  int BMAX = (pp->BMAX << 20) - 8 ;
  unsigned char *buffer = halloc (BMAX + 8, h) ;
  unsigned char *buffer2 = halloc (BMAX + 8, h) ;
  int pos = 0 ;
  BOOL done = FALSE ;
  long int nBytes = 0 ;
  int nPuts = 0 ;
  BOOL pairedEnd = bb ? bb->rc.pairedEnd : FALSE ;
  CHAN *chan = pp->plChan ;
  gzFile file = 0 ;
  BOOL debug = FALSE ;

  DnaFormat format = rc->format ;
  const char *fileName1 = rc->fileName1 ;
  char tBuf[25] ;
  clock_t t1, t2 ;
  unsigned char prefix = '>' ;
  switch (format)
    {
    case FASTQ2:
    case FASTQ:
      prefix = '@' ;
      break ;
    default:
      break ;
    }

  t1 = clock () ;

  if (! strcmp (fileName1, "-"))   /* -i - : read from a pipe, gzread recognizes if the data are compressed */
    file = gzdopen (dup (STDIN_FILENO), "r") ;
  else
    file = gzopen (fileName1, "r") ;
  if (! file)
    messcrash ("\ncannot gzopen target file %s", fileName1) ;

  while (!done)
    {
      int err = 0 ;
      int bytes = gzread (file, buffer + pos, BMAX - pos) ;
      unsigned char *cp, *cq ;

      bytes += pos ;
      if (bytes < BMAX)
        {
          done = TRUE ;
          if (! gzeof (file))
            messcrash ("Error %s in gzread %s", gzerror (file, &err), fileName1) ;
        }
      else
        {
          /* -----------------------------------------------------------
           * Find the boundary of the last complete record in [buffer, buffer+bytes).
           * We scan backward for a '\n' immediately followed by the record
           * prefix ('>' or '@'), then apply format-specific checks.
           * cp is updated to the found '\n' on each retry so we never
           * re-scan bytes we have already examined.
           * ----------------------------------------------------------- */
          unsigned char *end = buffer + bytes ;   /* one past last valid byte  */
          unsigned char *lo  = buffer + 1 ;       /* never retreat past here   */
          cp = end ;
          pos = 0 ;

        moveBack:
          /* Portable backward scan for '\n' in [lo, cp) */
          {
            unsigned char *scan = cp - 1 ;
            while (scan >= lo && *scan != '\n')
              scan-- ;
            if (scan < lo)
              messcrash ("saParseFastac (%s) found a read > BMAX=%d", fileName1, BMAX) ;
            cp = scan ;   /* cp now points at the '\n' before the candidate record */
          }
          if (cp[1] != prefix)
            goto moveBack ;

          switch (format)
            {
            default: break ;

            case FASTC:
	      cq = ustrchr (cp + 0, '\n') ;
	      if (!cq)          /* ID line not complete -- move back one record */
		goto moveBack ;

	      break ;
	      
            case FASTA2:
              cq = ustrchr (cp + 1, '\n') ;
              if (!cq)          /* ID line not complete -- move back one record */
                goto moveBack ;
              if (cq[-1] != '1') /* not read 1 of a pair */
                goto moveBack ;
              break ;

            case FASTQ:
            case FASTQ2:
              /* Confirm we are on an id line, not on a quality line starting with @
               * A record is 4 lines:  @id, dna, +, quality
               * so 2 lines below an id line, we expect a +
               * whereas 2 lines below a quality line we find the dna of the next read
               * If these lines are not complete in this buffer -- move back
               */
              cq = memchr (cp + 1, '\n', end - cp - 1) ;                /* end of the id line */
              cq = cq ? memchr (cq + 1, '\n', end - cq - 1) : 0 ;       /* end of the dna line */
              if (! cq || cq + 1 >= end || cq[1] != '+')
                goto moveBack ;
              if (format == FASTQ2)
                {
                  cq = ustrchr (cp + 1, '\n') ;
                  if (!cq)          /* ID line not complete */
                    goto moveBack ;
                  if (cq[-1] != '1') /* not read 1 of a pair */
                    goto moveBack ;
                }
              break ;
            }

          cp++ ;                            /* step past '\n' to first byte of record */
          pos   = end - cp ;               /* bytes of the partial record to preserve */
          memcpy (buffer2, cp, pos) ;      /* save remnant                            */
          bytes = (int)(cp - buffer) ;     /* bytes to process this round             */
          cp[0] = 0 ;                      /* terminate the block for the parser      */
        }

      nBytes += bytes ;
      if (nBytes <= 0)
        messcrash ("No sequence found in file %s\n", fileName1) ;

      /* create a data block */
      bb = &b ;
      memset (bb, 0, sizeof (BB)) ;
      bb->h = ac_new_handle () ;

      bb->rc.format   = format ;
      bb->rc.pairedEnd = pairedEnd ;
      bb->rc.jump5r1  = rc ? rc->jump5r1 : 0 ;
      bb->rc.jump5r2  = rc ? rc->jump5r2 : 0 ;

      bb->run   = rc ? rc->run : 0 ;
      bb->start = timeNow () ;
      /*
        bb->lane = atomic_fetch_add (rc ? &(rc->lane) : &lane, 1) + 1 ;
      */
      bb->lane = atomic_fetch_add_explicit (arrp (pp->runLanes, bb->run, atomic_int), 1, memory_order_relaxed) + 1 ;
      bb->isPilot = (rc && rc->isFirstFile && nPuts == 0) ? TRUE : FALSE ;

      bb->cpuStats      = arrayHandleCreate (128, CpuSTAT, bb->h) ;
      bb->rc.fileName1  = fileName1 ;

      /* copy the buffer */
      bb->r1Buffer = halloc (bytes + 32, bb->h) ;
      memcpy (bb->r1Buffer, buffer, bytes) ;
      if (1)
        bb->r1Buffer[bytes] = '0' ;
      else
        {
          for (int i = 0 ; i < 32 ; i++)
            bb->r1Buffer[bytes + i] = 0 ;
        }
      bb->r1Buffer[bytes] = '\n' ;

      /* position the remnant */
      if (! done) memcpy (buffer, buffer2, pos) ;
      bb->nSeqs = 100 ;  /* a guess */

      t2 = clock () ;
      saCpuStatRegister ("2.FastaSequenceParser", pp->agent, bb->cpuStats, t1, t2, bytes) ;
      t1 = t2 ;

      /* export the data block to the channel */
      nPuts++ ;
      channelPut (chan, bb, BB) ; /* do not use bb->h after this line, it may already be freed */
    }



  gzclose (file) ;
  ac_free (h) ;


  if (debug)
    {
      int lane = atomic_fetch_add (arrp (pp->runLanes, bb->run, atomic_int), 0) ;
      printf ("--- %s: Stop FastaSequenceParser %d blocks %ld bytes file %s\n",
              timeBufShowNow (tBuf), lane, nBytes, fileName1) ;
    }

  return nPuts ;
} /* saParseFastac */

/********************************************************************************************************************/
/******************************** sra streaming and caching  ********************************************************/
/********************************************************************************************************************/

static void sraCachingOut (ACEOUT *ao1p, ACEOUT *ao2p, const char *sraID
			   , BOOL fastq, BOOL isPaired, BOOL split_pairs, AC_HANDLE h0)
{
  AC_HANDLE h = ac_new_handle () ;
  char *fNam = 0, *fNam2 = 0 ;

  if (! isPaired)
    split_pairs = FALSE ;

  if (! isPaired)
    {
      if (fastq)
	fNam = hprintf (h, "SRA/%s.fastq", sraID) ;
      else
	fNam = hprintf (h, "SRA/%s.fasta", sraID) ;
    }
  else if (isPaired && !split_pairs)
    {
      if (fastq)
	fNam = hprintf (h, "SRA/%s.sample_12.fastq", sraID) ;
      else
	fNam = hprintf (h, "SRA/%s.sample_12.fasta", sraID) ;
    }
  else /* isPaired && split_pairs */
    {
      if (fastq)
	{
	  fNam  = hprintf (h, "SRA/%s_R1.fastq", sraID) ;
	  fNam2 = hprintf (h, "SRA/%s_R2.fastq", sraID) ;
	}
      else
	{
	  fNam  = hprintf (h, "SRA/%s_R1.fasta", sraID) ;
	  fNam2 = hprintf (h, "SRA/%s_R2.fasta", sraID) ;
	}
    }

  *ao1p = *ao2p = 0 ;
  if (fNam)
    {
      char *cr = filName (fNam, 0, "r") ;
      if (cr)
	fprintf (stderr, "Found cached file %s\n", fNam) ;
      else
	{
	  cr = filName (fNam, ".gz", "r") ;
	  if (cr)
	    fprintf (stderr, "Found cached file %s.gz\n", fNam) ;
	}
      if (!cr)
	{
	  *ao1p = aceOutCreate (fNam, 0, TRUE, h0) ;
	  if (!ao1p)
	    messcrash ("\nCannot create the SRA cache file %s", fNam) ;
	}
    }
  if (fNam && fNam2)
    {
      char *cr = filName (fNam2, 0, "r") ;
      if (cr)
	fprintf (stderr, "Found cached file %s\n", fNam2) ;
      else
	{
	  cr = filName (fNam2, ".gz", "r") ;
	  if (cr)
	    fprintf (stderr, "Found cached file %s.gz\n", fNam2) ;
	}
      if (! cr)
	{
	  *ao2p = aceOutCreate (fNam2, 0, TRUE, h0) ;
	  if (!*ao2p)
	    messcrash ("\nCannot create the SRA cache file %s", fNam2) ;
	}
      if (*ao2p && ! *ao1p)
	messcrash ("Only file %s exists, please remove it", fNam) ; 
    }
  ac_free (h) ;
  return ;
} /* sraCachingOut */

/**************************************************************/

static void sraCacheDo (ACEOUT ao1, ACEOUT ao2,	const char *seq, const char *seq2, BOOL fastq)
{
  if (seq && ao1) /* all data goes in same file */
    {
      aceOut (ao1, fastq ? "@" : ">") ;
      aceOut (ao1, seq+1) ;
      if (seq2 && ao2) /* all data goes in same file */
	{
	  aceOut (ao2, fastq ? "@" : ">") ;
	  aceOut (ao2, seq2+1) ;
	}
    }
} /* sraCacheDo */

/**************************************************************/

int saParseSraDownload (PP *pp, const char *sraID)
{
  AC_HANDLE h = ac_new_handle () ;
  char *fNam = 0 ;
  char *cr = 0 ; 
  ACEOUT ao1 = 0, ao2 = 0 ; 
  char tBuf[25] ;
  BOOL fastq = pp->fastq ;
  BOOL split_pairs = pp->split_pairs ;

  if (!filCreateDir("./SRA"))
    messcrash ("\nCannot create or cannot write in the SRA cache directory ./SRA") ;

  {{  /* check in the cache */
      cr = 0 ;

      if (! fastq)  /* fastq contains fasta, no need to download again */
	{
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.fasta", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.sample_12.fasta", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s_R2.fasta", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.fasta.gz", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s_R2.fasta.gz", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.sample_12.fasta.gz", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	}      

      else   /* fastq requested */
	{
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.fastq", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.sample_12.fastq", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s_R2.fastq", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.fastq.gz", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s_R2.fastq.gz", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	  if (! cr)
	    {
	      fNam = hprintf (h, "SRA/%s.sample_12.fastq.gz", sraID) ;
	      cr = filName (fNam, 0, "r") ;
	    }
	}
      
      if (cr)
	{            /* file already in cache */
	  fprintf (stderr, "File %s already in cache\n", cr) ;	  
	  ac_free (h) ;
	  return 0 ;
	}
    }}
  /* download */
  
  SRAReadBatch* sra = SRAReadBatchNew(sraID);
  BOOL firstPass = TRUE ;
  float Gb = pp->maxSraGb ;
  long int bMax = Gb * (1000000000L) ;  /* to be in decimal Gigabases */

  int nn = 0 ;
  int BMAX = 1 << 23 ; /* 8 Mb */
    
  fprintf (stderr, "%s : SRA download %s ", timeBufShowNow(tBuf), sraID) ;
  if (Gb) fprintf (stderr, "(top %.3f GigaBases) ", Gb) ;

  while (Gb == 0 || bMax > 0)
    {
      int num_bases = BMAX ;
      if (Gb && num_bases > bMax) num_bases = bMax ;

      SraGetReadBatch (sra, num_bases, fastq, split_pairs) ;
      if (sra->seq)
	{
	  if (Gb > 0) bMax -= sra->num_bases ;
	  nn++ ;
	  if (firstPass)
	    sraCachingOut (&ao1, &ao2, sraID, fastq, sra->is_paired, split_pairs, h) ;
	  firstPass = FALSE ;
	  fprintf (stderr, ".") ;

	  if (!ao1 && ! ao2)
	    break ;
	  if (ao1 || ao2)
	    sraCacheDo (ao1, ao2, sra->seq, sra->seq2, fastq) ;
	}
      else
	break ;
    }
  SRAReadBatchFree(sra);
  if (ao1)
    fprintf (stderr, " %s downloaded %d data blocks infile %s\ndone: %s\n", sraID, nn, aceOutFileName (ao1), timeBufShowNow(tBuf)) ;
  else
    fprintf (stderr, " %s not found, sorry\n", sraID) ;
  
  ac_free (h) ;
  return 0 ;
} /* saSequenceParseSraDownload */

/********************************************************************************************************************/
/******************************** sequence parsing format choice ***************************************************/
/********************************************************************************************************************/

void saParse (const PP *pp, RC *rc) 
{
  DnaFormat format = rc->format ;
  int nPuts = 0 ;
  
  if (format == SRA)
    nPuts = sraSequenceParser (pp, rc, 0, 0, 0) ;
  else if (!rc->fileName2)
    nPuts = saParseFastac (pp, rc) ;
  else
    nPuts = otherSequenceParser (pp, rc, 0, 0, 0) ;

  SLS sls = {0} ;
  sls.n = nPuts  ; sls.run = rc->run ;
  channelPut (pp->npChan, &sls, SLS) ; /* how many blocks in that run */
  return ;
} /* saSequenceParse */

/********************************************************************************************************************/
/******************************** sequence file parsing utilities ***************************************************/
/********************************************************************************************************************/


