/*
 * sa.config.c

 * This module is part of the sortalign package
 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH
 * Created April 18, 2025

 * This is public.


 * This module parses the various configuration files
 * which define the sequence files to be aligned, the target genome
 * and its annotations (gens, exons, introns ...)
 */

#include "sa.h"
#include <unistd.h>    /* access, unlink, getpid */
#include <sys/stat.h>

static void saSlInit (PP *pp)
{
  /* if you edit the SL table, also edit the corresponding table in solexa.c */
  char *slu[] = { "GGTTTAATTACCCAAGTTTGAG" ,    /* SL1 */
	 	  "GGTTTTAACCCAGTTACTCAAG" ,    /* SL2 */
	 	  "GGTTTTAACCCAGTTAACCAAG" ,    /* SL3 */
		  "GGTTTTAACCCAGTTTAACCAAG" ,    /* SL4 */
     		  "GGTTTTAACCCAGTTACCAAG" ,    /* SL5 */
 	 	  "GGTTTAAAACCCAGTTACCAAG" ,    /* SL6 */
 	 	  "GGTTTTAACCCAGTTAATTGAG" ,    /* SL7 */
 		  "GGTTTTTACCCAGTTAACCAAG" ,    /* SL8 */
		  "GGTTTATACCCAGTTAACCAAG" ,    /* SL9 */
		  "GGTTTTAACCCAAGTTAACCAAG" ,    /* SL10 */
 		  "GGTTTTAACCAGTTAACTAAG" ,    /* SL11 */
		  "GGTTTTAACCCATATAACCAAG" ,    /* SL12 */
		  /* existe pas
		   * "GTTTTTAACCCAGTTACTCAAG" ,   SL13 
 	 	   * "GGTTTTTAACCCAGTTACTCAAG" ,   SL14 
		   */
		  0 } ;

  pp->SLs = arrayHandleCreate (SLMAX, char*, pp->h) ;  

  for (int i = 0 ; i < SLMAX && slu[i] ; i++)
    {
      char *cs = slu[i] ;
      if (! cs || ! *cs) break ;
      int k = strlen (cs) ;
      char *buf = halloc (k+1, pp->h) ;
      for (int j = 0 ; j < k ; cs++, j++)
	{
	  char c = dnaEncodeChar [(int)*cs] ;
	  buf[j] = c ;
	}
      buf[k] = 0 ;
      array (pp->SLs, i, char *) = buf ;
    }
  return ;
} /* saSlInit */

/*********************************************************************/

/* Accept only plain names
 *   the names chosen by the user are used to construct file names, and possibly shell commands
 *   the list of accepted characters is explicit, everything else is rejected
 */
static BOOL saIsPlainName (const char *cp, int ln)
{
  if (ln < 1 || ln > 200)
    return FALSE ;
  for (int i = 0 ; i < ln ; i++)
    {
      char c = cp[i] ;
      if (c >= 'a' && c <= 'z') continue ;
      if (c >= 'A' && c <= 'Z') continue ;
      if (c >= '0' && c <= '9') continue ;
      if (c == '_') continue ;
      if (i && (c == '.' || c == '-')) continue ; /* cannot be the first letter: no hidden file, no -option */
      return FALSE ;
    }
  return TRUE ;
} /* saIsPlainName */

/*********************************************************************/

BOOL saSanitizeRunName (const char *nam)
{
  return nam && saIsPlainName (nam, strlen (nam)) ;
} /* saSanitizeRunName */

/*********************************************************************/
/* same rule for all the components of a path, but accept  /  .  ..  and hidden directories */
BOOL saSanitizeDirName (const char *nam)
{
  const char *cp = nam ;

  if (! cp || ! *cp)
    return FALSE ;
  while (*cp)
    {
      if (*cp == '/')
	{ cp++ ; continue ; }
      int ln = strcspn (cp, "/") ;
      int n = 0 ;
      while (n < ln && n < 2 && cp[n] == '.')
	n++ ;
      if (n < ln && ! saIsPlainName (cp + n, ln - n))
	return FALSE ;
      cp += ln ;
    }
  return TRUE ;
} /* saSanitizeDirName */

/*********************************************************************/

static void saBadDirName (const char *param, const char *nam)
{
  saUsage (hprintf (0, "Bad directory name  %s \"%s\"\n// please only use characters a-z A-Z 0-9 and . - _ (and / to separate the directories), no space, no special character"
		    , param, nam), 0, 0) ;
} /* saBadDirName */

/*********************************************************************/
/* the names of all the files created by --createIndex, in this version or in the previous ones */
static BOOL saIsIndexFile (const char *nam)
{
  const char *known[] = { "seedLength", "tConfig", "targetSizes.txt", "sortalign.testFile", "miRNA.mature.fasta"
			  , "smallGenes.fasta", "smallGenes.fasta.gz", "longRnas.fasta", "longRnas.fasta.gz"
			  , 0 } ;
  int ln = strlen (nam) ;

  for (int i = 0 ; known[i] ; i++)
    if (! strcmp (nam, known[i]))
      return TRUE ;
  if (! strncmp (nam, "cws", 3))                              /* cws.sortali.12, cwsN.2, cwsShort */
    return TRUE ;
  if (ln > 8 && ! strcmp (nam + ln - 8, ".sortali"))          /* dna.sortali, geneBoxes.sortali */
    return TRUE ;
  return FALSE ;
} /* saIsIndexFile */

/*********************************************************************/
/* Verify that the directory only contains the files of a previous index
 * otherwise crash without deleting anything
 * if doClean, remove these files one by one, never use rm -rf
 */
static void saIndexDirCheck (const char *dirName, BOOL doClean)
{
  AC_HANDLE h = ac_new_handle () ;
  
  for (int pass = 0 ; pass < (doClean ? 2 : 1) ; pass++)
    {
      struct dirent *dp ;
      DIR *dir = opendir (dirName) ;

      if (! dir)
	messcrash ("\nCannot access the index directory %s\n", dirName) ;
      while ((dp = readdir (dir)))
	{
	  const char *nam = dp->d_name ;
	  if (! strcmp (nam, ".") || ! strcmp (nam, "..") || ! strncmp (nam, ".nfs", 4))
	    continue ;
	  char *fNam = hprintf (h, "%s/%s", dirName, nam) ;
	  struct stat st ;
	  if (pass == 0)
	    {
	      if (! saIsIndexFile (nam) || lstat (fNam, &st) || S_ISDIR (st.st_mode))
		messcrash ("\n--createIndex %s : this directory already exists and contains the file\n\t%s\nwhich does not belong to an index. Nothing was deleted.\nPlease choose another directory name, or clean up this directory yourself\n"
			   , dirName, nam) ;
	    }
	  else if (unlink (fNam))
	    messcrash ("\n--createIndex %s : cannot remove the file %s of the previous index\n", dirName, nam) ;
	}
      closedir (dir) ;
    }
  ac_free (h) ;
} /* saIndexDirCheck */

/*********************************************************************/

void saConfigCleanIndexDir (PP *pp)
{
  saIndexDirCheck (pp->indexName, TRUE) ;
} /* saConfigCleanIndexDir */

/*********************************************************************/
/* verify that we can write and read back a file in this directory, then remove this file */
static BOOL saIsDirWritable (const char *dirName)
{
  AC_HANDLE h = ac_new_handle () ;
  BOOL ok = FALSE ;
  int n = getpid (), n2 = 0 ;
  char *fNam = hprintf (h, "%s/.magic2.test.%d", dirName, n) ;
  FILE *f = fopen (fNam, "w") ;

  if (f)
    {
      fprintf (f, "%d\n", n) ;
      ok = (fclose (f) == 0) ;
      f = ok ? fopen (fNam, "r") : 0 ;
      ok = (f && fscanf (f, "%d", &n2) == 1 && n == n2) ;
      if (f) fclose (f) ;
      unlink (fNam) ;
    }
  ac_free (h) ;
  return ok ;
} /* saIsDirWritable */

/*********************************************************************/

void saConfigIsIndexAccessible (PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  
  if (! pp->indexName)
    saUsage ("Missing parameter --index", 0, 0) ;
  if (! saSanitizeDirName (pp->indexName))
    saBadDirName (pp->createIndex ? "--createIndex" : "-x", pp->indexName) ;
  
  if (pp->createIndex)
    {
      if (! filCreateDir (pp->indexName))
	saUsage (hprintf (h, "Cannot create the index directory: %s", pp->indexName), 0, 0) ;
      saIndexDirCheck (pp->indexName, FALSE) ;  /* crash now rather than later */
      if (! saIsDirWritable (pp->indexName))
	saUsage (hprintf (h, "Cannot write in the index directory: %s", pp->indexName), 0, 0) ;
    }
  else
    { /* the aligner only reads the index, which may belong to someone else */
      if (access (hprintf (h, "%s/tConfig", pp->indexName), R_OK))
	saUsage (hprintf (h, "Cannot read the index -x %s, please create it using --createIndex", pp->indexName), 0, 0) ;
    }
  ac_free (h) ;
} /* saConfigIsIndexAccessible */

/*********************************************************************/

void saConfigIsOutDirWritable (PP *pp)
{
  if (pp->outFileName)
    {
      AC_HANDLE h = ac_new_handle () ;
      char *buf = strnew (pp->outFileName, h) ;
      char *cp = buf + strlen(buf) - 1 ;

      if (! saSanitizeDirName (buf))
	saBadDirName ("-o", buf) ;
      while (cp > buf && *cp == '/') *cp-- = 0 ;

      if (! filCreateDir (buf) ||
	  ! filCreateDir (hprintf (h, "%s/hits", buf)) ||
	  (pp->wiggle && ! filCreateDir (hprintf (h, "%s/wiggles", buf)))
	  )
	messcrash ("Failed to create the output directory -o %s\n", buf) ;
      if (! saIsDirWritable (buf))
	saUsage (hprintf (h, "Cannot write in the output directory -o %s", buf), 0, 0) ;

      pp->outFileName = hprintf (pp->h, "%s/", buf) ;
      ac_free (h) ;
    }
  
  return ;
} /* saConfigIsOutDirWritable */

/*********************************************************************/
/*********************************************************************/
/* TRUE if nam[0,ln[ ends on suffix, for example x.FASTQ on .fastq, but not a.fastq/x or .fastq */
static BOOL hasSuffix (const char *nam, int ln, const char *suffix)
{
  int n = strlen (suffix) ;
  return (ln > n && nam[ln-n-1] != '/' && ! strncasecmp (nam + ln - n, suffix, n)) ? TRUE : FALSE ;
} /* hasSuffix */

/*********************************************************************/
/* SRR, ERR, DRR followed by a number */
static BOOL isSraName (const char *nam)
{
  if (strncmp (nam, "SRR", 3) && strncmp (nam, "ERR", 3) && strncmp (nam, "DRR", 3))
    return FALSE ;
  nam += 3 ;
  return *nam && strspn (nam, "0123456789") == strlen (nam) ;
} /* isSraName */

/*********************************************************************/
/* Recognize the format of a sequence file using the end of its name
 * returns the length of the name without the recognized suffixes
 */
static int saFormatFromName (const char *nam, DnaFormat *formatp, BOOL *isInterleavedp)
{
  static const struct { const char *suffix ; DnaFormat format ; } ss[] = {
    { ".fasta", FASTA }, { ".fa", FASTA }, { ".fna", FASTA }
    , { ".fastq", FASTQ }, { ".fq", FASTQ }
    , { ".fastc", FASTC }
    , { 0, 0 }
  } ;
  int ln = strlen (nam) ;

  *formatp = 0 ;
  *isInterleavedp = FALSE ;
  if (hasSuffix (nam, ln, ".gz"))
    ln -= 3 ;
  for (int i = 0 ; ss[i].suffix ; i++)
    if (hasSuffix (nam, ln, ss[i].suffix))
      {
	ln -= strlen (ss[i].suffix) ;
	*formatp = ss[i].format ;
	break ;
      }
  if (*formatp && hasSuffix (nam, ln, ".sample_12"))
    { ln -= 10 ; *isInterleavedp = TRUE ; }
  if (! *formatp && isSraName (nam))
    *formatp = SRA ;
  return ln ;
} /* saFormatFromName */

/*********************************************************************/
/* properties of a sequence file and of its run
 * initialized with the parameters of the command line, which can be modified file by file in column 3 of the -I file
 */
typedef struct fileOptStruct {
  DnaFormat format ;       /* 0: use the file name */
  BOOL interleaved ;
  int jump5r1, jump5r2 ;   /* number of bases to jump at the 5 prime end of read 1 and read 2 */
} FILEOPT ;

typedef struct runOptStruct { /* explicit choices in the -I file, valid for the whole run */
  int isRna ;              /* 2: RNA, -2: DNA, 0: not specified */
  const char *adaptor1, *adaptor2 ;
  const char *species ;
  int strand ;             /* 1: forward, -1: reverse, 2: unstranded, 0: not specified */
} RUNOPT ;

static void saFileOptInit (const PP *pp, FILEOPT *fo)
{
  memset (fo, 0, sizeof (FILEOPT)) ;
  if (pp->raw) fo->format = RAW ;
  if (pp->fasta) fo->format = FASTA ;
  if (pp->fastq) fo->format = FASTQ ;
  if (pp->fastc) fo->format = FASTC ;
  if (pp->sra) fo->format = SRA ;
  fo->interleaved = pp->interleaved ;
  if (pp->jump5read1 < 0 || pp->jump5read2 < 0)
    saUsage ("parameters --jump5read1 and --jump5read2 should be positive", 0, 0) ;
  fo->jump5r1 = pp->jump5read1 ;
  fo->jump5r2 = pp->jump5read2 ;
} /* saFileOptInit */

/*********************************************************************/
/* adaptor sequence, 30 letters are used */
static void saAdaptorEncode (unsigned char *buf, const char *seq, const char *where)
{
  int n = 0 ;
  memset (buf, 0, 32) ;
  if (seq)
    {
      for (const char *cp = seq ; *cp ; cp++, n++)
	{
	  char c = ((*cp >= 'a' && *cp <= 'z') || (*cp >= 'A' && *cp <= 'Z')) ? dnaEncodeChar[(int)*cp] : 0 ;
	  if (! c)
	    saUsage (hprintf (0, "Bad adaptor sequence %s, %s, please only use the letters A T G C N", seq, where), 0, 0) ;
	  if (n < 30)
	    buf[n] = c ;
	}
      if (! n)
	saUsage (hprintf (0, "Empty adaptor sequence, %s", where), 0, 0) ;
    }
} /* saAdaptorEncode */

/*********************************************************************/
/* fill rc for one file or pair of files: format, file names */
/* check that the sequence file exists and is not a directory, return its full name */
static const char *saConfigFileName (PP *pp, const char *name, const char *where)
{
  struct stat st ;
  const char *cr = name && *name ? filName (name, 0, "r") : 0 ;

  if (! name || ! *name)
    saUsage (hprintf (0, "Missing file name, in a pair file1+file2, %s", where), 0, 0) ;
  if (! cr)
    saUsage (hprintf (0, "Cannot open sequence file %s, %s", name, where), 0, 0) ;
  if (! stat (cr, &st) && S_ISDIR (st.st_mode))
    saUsage (hprintf (0, "%s is a directory, not a sequence file, %s", name, where), 0, 0) ;
  return strnew (cr, pp->h) ;
} /* saConfigFileName */

/*********************************************************************/

static void saConfigOneFile (PP *pp, RC *rc, int run, Array runStats
			     , const char *name1, const char *name2
			     , const FILEOPT *fo, const char *where)
{
  BOOL isPipe = ! strcmp (name1, "-") ;
  BOOL isInterleaved = FALSE ;
  DnaFormat format = 0 ;

  saFormatFromName (name1, &format, &isInterleaved) ;
  /* the user can override the defaults
   * but if SRR123 is not a local file, it remains an SRA run, and --fastq just means: cache the quality factors
   */
  if (fo->format == SRA)
    { if (! isPipe) format = SRA ; }
  else if (fo->format && (format != SRA || filName (name1, 0, "r")))
    format = fo->format ;
  if (! format)
    format = FASTA ; /* default */

  if (format == SRA && name2)
    saUsage (hprintf (0, "The SRA run %s cannot be paired to %s, %s", name1, name2, where), 0, 0) ;
  if (! name2 && (isInterleaved || fo->interleaved))
    {
      if (format == FASTA) format = FASTA2 ;
      if (format == FASTQ) format = FASTQ2 ;
    }
  
  if (format == SRA || isPipe)  /* SRA: check in the cache, pipe: nothing to check */
    rc->fileName1 = strnew (name1, pp->h) ;
  else
    rc->fileName1 = saConfigFileName (pp, name1, where) ;
  if (name2)
    rc->fileName2 = saConfigFileName (pp, name2, where) ;

  rc->run = run ;
  rc->format = format ;
  rc->jump5r1 = fo->jump5r1 ;
  rc->jump5r2 = fo->jump5r2 ;
  if (rc->fileName2 || format == FASTC || format == FASTA2 || format == FASTQ2)
    rc->pairedEnd = TRUE ;

  RunSTAT *rs = arrayp (runStats, run, RunSTAT) ;
  rc->isFirstFile = rs->p.nFiles ? FALSE : TRUE ;
  rs->p.nFiles += rc->fileName2 ? 2 : 1 ;
} /* saConfigOneFile */

/*********************************************************************/
/* Register the parameters imposed by the user, one RUNPAR per run
 * the -I file has priority over the command line
 */
static void saConfigRunPar (PP *pp, Array runOpts)
{
  AC_HANDLE h = ac_new_handle () ;
  int runMax = dictMax (pp->runDict) + 1 ;
  Array users = arrayHandleCreate (runMax + 1, RUNPAR, h) ;

  if (pp->isRna && pp->isDna)
    saUsage ("conflicting parameters --RNA and --DNA", 0, 0) ;
  for (int run = 0 ; run < runMax ; run++)
    {
      RUNPAR *up = arrayp (users, run, RUNPAR) ;
      RUNOPT *ro = arrayp (runOpts, run, RUNOPT) ;
      const char *a1 = ro->adaptor1 ? ro->adaptor1 : pp->rawAdaptor1R ;
      const char *a2 = ro->adaptor2 ? ro->adaptor2 : pp->rawAdaptor2R ;
      const char *w1 = ro->adaptor1 ? hprintf (h, "Adaptor1= in file -I %s", pp->inConfigFileName) : "parameter --adaptor1" ;
      const char *w2 = ro->adaptor2 ? hprintf (h, "Adaptor2= in file -I %s", pp->inConfigFileName) : "parameter --adaptor2" ;
      
      up->isRna = ro->isRna ? ro->isRna : (pp->isRna ? 2 : (pp->isDna ? -2 : 0)) ;
      up->strand = ro->strand ? ro->strand : pp->strand ;
      up->isWorm = ro->species ? ! strcasecmp (ro->species, "worm") : pp->isWorm ; /* same rule as --species */
      if (up->isWorm && ! pp->SLs)
	saSlInit (pp) ;
      up->errCost = pp->errCost ;
      up->minAli[0] = pp->minAli > 0 ? pp->minAli : 0 ;
      up->minScore[0] = pp->minScore > 0 ? pp->minScore : 0 ;
      up->userAdaptors = (a1 || a2) ? TRUE : FALSE ;
      /* we expect adaptor 1 to be the top strand exit adaptor of read 1, as exported by our adaptor profile
       *           adaptor 2 to be the minus strand exit adaptor of read 2, as exported by our adaptor profile
       */
      saAdaptorEncode (up->adaptors.a1L, a2, w2) ;
      saAdaptorEncode (up->adaptors.a2L, a1, w1) ;
      saAdaptorEncode (up->adaptors.a1R, a1, w1) ;
      saAdaptorEncode (up->adaptors.a2R, a2, w2) ;
    }
  saRunParInit (users) ;
  ac_free (h) ;
} /* saConfigRunPar */

/*********************************************************************/
/* Split a line of the -I file into 3 columns
 *   tab delimited, some columns may be empty, or space delimited
 *   # starts a comment
 */
static int saSplitLine (char *line, char *cols[3])
{
  BOOL isTab ;
  int nn = 0 ;

  for (char *cp = line ; *cp ; cp++)
    if (*cp == '#' && (cp == line || cp[-1] == ' ' || cp[-1] == '\t'))
      { *cp = 0 ; break ; }
  isTab = strchr (line, '\t') ? TRUE : FALSE ;
  cols[0] = cols[1] = cols[2] = "" ;
  
  for (char *cp = line ; cp && nn < 3 ; nn++)
    {
      char *cq ;
      while (*cp == ' ') cp++ ;
      cq = nn < 2 ? strchr (cp, isTab ? '\t' : ' ') : 0 ; /* column 3 is the rest of the line */
      if (cq) *cq++ = 0 ;
      cols[nn] = cp ;
      for (char *cr = cp + strlen (cp) - 1 ; cr >= cp && (*cr == ' ' || *cr == '\t' || *cr == '\r') ; cr--)
	*cr = 0 ;
      cp = cq ;
    }
  return cols[0][0] ? nn : 0 ;
} /* saSplitLine */

/*********************************************************************/
/* parse column 3 of the -I file */
static void saParseOptions (PP *pp, char *cp, FILEOPT *fo, RUNOPT *ro, BOOL isPair, const char *where)
{
  char *cq ;

  for ( ; cp ; cp = cq)
    {
      int k = 0 ;
      char dummy ;
      int isRna = 0 ;
      const char **adaptorp = 0 ;

      cp += strspn (cp, ", \t") ;
      cq = strpbrk (cp, ", \t") ;
      if (cq) *cq++ = 0 ;
      if (! *cp)
	continue ;

      if (! strcasecmp (cp, "fasta")) fo->format = FASTA ;
      else if (! strcasecmp (cp, "fastq")) fo->format = FASTQ ;
      else if (! strcasecmp (cp, "fastc")) fo->format = FASTC ;
      else if (! strcasecmp (cp, "raw")) fo->format = RAW ;
      else if (! strcasecmp (cp, "SRA")) fo->format = SRA ;
      else if (! strcasecmp (cp, "interleaved") || ! strcasecmp (cp, "sample_12"))
	{
	  if (isPair)
	    saUsage (hprintf (0, "Option %s is incompatible with a pair of files file1+file2, %s", cp, where), 0, 0) ;
	  fo->interleaved = TRUE ;
	}
      else if (! strcasecmp (cp, "RNA")) isRna = 2 ;
      else if (! strcasecmp (cp, "DNA")) isRna = -2 ;
      else if (! strncasecmp (cp, "Adaptor1=", 9)) { adaptorp = &(ro->adaptor1) ; cp += 9 ; }
      else if (! strncasecmp (cp, "Adaptor2=", 9)) { adaptorp = &(ro->adaptor2) ; cp += 9 ; }
      else if (! strncasecmp (cp, "strand=", 7) && (k = saStrandFromName (cp + 7)))
	{
	  if (ro->strand && ro->strand != k)
	    saUsage (hprintf (0, "Two different strands are specified for the same run, %s", where), 0, 0) ;
	  ro->strand = k ;
	}
      else if (! strncasecmp (cp, "species=", 8) && cp[8])
	{
	  if (ro->species && strcasecmp (ro->species, cp + 8))
	    saUsage (hprintf (0, "Two different species %s and %s are specified for the same run, %s", ro->species, cp + 8, where), 0, 0) ;
	  ro->species = strnew (cp + 8, pp->h) ;
	}
      else if (! strncasecmp (cp, "jump5read1=", 11) && sscanf (cp + 11, "%d%c", &k, &dummy) == 1 && k >= 0) fo->jump5r1 = k ;
      else if (! strncasecmp (cp, "jump5read2=", 11) && sscanf (cp + 11, "%d%c", &k, &dummy) == 1 && k >= 0) fo->jump5r2 = k ;
      else
	saUsage (hprintf (0, "Unknown option %s in column 3, %s\n// please use: RNA DNA fasta fastq fastc interleaved Adaptor1=<seq> Adaptor2=<seq> strand=<forward|reverse|unstranded> species=worm jump5read1=<n> jump5read2=<n>"
			  , cp, where), 0, 0) ;

      /* these properties are valid for all the files of the run */
      if (isRna)
	{
	  if (ro->isRna && ro->isRna != isRna)
	    saUsage (hprintf (0, "Both RNA and DNA are specified for the same run, %s", where), 0, 0) ;
	  ro->isRna = isRna ;
	}
      if (adaptorp)
	{
	  if (*adaptorp && strcasecmp (*adaptorp, cp))
	    saUsage (hprintf (0, "Two different sequences %s and %s are specified for the same adaptor of the same run, %s", *adaptorp, cp, where), 0, 0) ;
	  *adaptorp = strnew (cp, pp->h) ;
	}
    }
} /* saParseOptions */

/*********************************************************************/

/* check the existence of the sequence files to be aligned
 * identify their absolute file names
 * associate each file to a run name and to its optional parameters
 */
Array saConfigGetRuns (PP *pp, Array runStats, int *nRunsToDop) 
{
  AC_HANDLE h = ac_new_handle () ;
  Array rcs = arrayHandleCreate (64, RC, pp->h) ;
  Array runOpts = arrayHandleCreate (64, RUNOPT, h) ;
  int nn = 0, run = 0 ;
  FILEOPT fo ;
  
  if (pp->inFileName)
    {   /* Split the individual file names, they are coma separated 
	 * Make the names absolute, and load them in the file-parser fp channel
	 *  all names must be loaded at once, otherwise we may have a deadlock
	 *  because the agents needing genome parser completion are not yet launched 
	 */
      char *cp, *cq, *cs ;
      BOOL hasPipe = FALSE ;
      
      if (! pp->runName)
	pp->runName = "runX" ;
      *nRunsToDop += dictAdd (pp->runDict, pp->runName, &run) ;
      saFileOptInit (pp, &fo) ;
      for (cp = strnew (pp->inFileName, h) ; cp ; cp = cq)
	{
	  cq = strchr (cp, ',') ;
	  if (cq) *cq++ = 0 ;
	  if (! *cp)
	    continue ;
	  cs = strchr (cp, '+') ;   /* pair of files */
	  if (cs) *cs++ = 0 ;
	  if (! strcmp (cp, "-"))   /* -i - : read from a pipe */
	    {
	      if (cs)
		saUsage ("Sorry, -i - cannot be paired to a second file, please interleave the reads and use --interleaved", 0, 0) ;
	      if (hasPipe)
		saUsage ("Sorry, the pipe -i - can only be read once", 0, 0) ;
	      hasPipe = TRUE ;
	    }
	  saConfigOneFile (pp, arrayp (rcs, nn++, RC), run, runStats, cp, cs, &fo, "parameter -i") ;
	}
      if (! nn)
	saUsage ("No sequence file in parameter -i", 0, 0) ;
    }
  else if (pp->inConfigFileName)
    {
      DICT *fDict = dictHandleCreate (64, h) ;
      ACEIN ai = aceInCreate (pp->inConfigFileName, 0, h) ;
      int line = 0 ;

      if (! ai)
	saUsage (hprintf (h, "Cannot find file -I %s specified on the command line", pp->inConfigFileName), 0, 0) ;
      while (aceInCard (ai))
	{
	  char *cols[3], *cs ;
	  const char *cp = aceInPos (ai) ;
	  
	  line++ ;
	  if (! cp || ! saSplitLine (strnew (cp, h), cols))
	    continue ;
	  nn++ ;
	  const char *where = hprintf (h, "line %d of file -I %s", line, pp->inConfigFileName) ;

	  /* column 1: file name or pair of files */
	  cs = strchr (cols[0], '+') ;
	  if (cs) *cs++ = 0 ;
	  if (! dictAdd (fDict, cols[0], 0))
	    saUsage (hprintf (h, "Duplicate file name %s, %s", cols[0], where), 0, 0) ;

	  /* column 2: run name */
	  if (*cols[1])
	    {
	      if (! saSanitizeRunName (cols[1]))
		saUsage (hprintf (h, "Bad run name \"%s\" in column 2, %s\n// a run name is used in file names, please only use characters a-z A-Z 0-9 and . - _  and start with a letter or a digit"
				  , cols[1], where), 0, 0) ;
	      *nRunsToDop += dictAdd (pp->runDict, cols[1], &run) ;
	    }
	  else
	    { /* default: the file name without its path and suffix, a/b/c.fasta.gz becomes c */
	      DnaFormat dummy1 ;
	      BOOL dummy2 ;
	      char *cr = strrchr (cols[0], '/') ;
	      char *nam = strnew (cr ? cr + 1 : cols[0], h) ;

	      nam[saFormatFromName (nam, &dummy1, &dummy2)] = 0 ;
	      if (! saSanitizeRunName (nam))
		nam = hprintf (h, "r.%d", nn) ;
	      if (! dictAdd (pp->runDict, nam, &run)) /* do not silently merge unrelated files */
		saUsage (hprintf (h, "The default run name %s is already used, %s\n// please provide the run name in column 2", nam, where), 0, 0) ;
	      (*nRunsToDop)++ ;
	    }

	  /* column 3: options */
	  saFileOptInit (pp, &fo) ;
	  saParseOptions (pp, cols[2], &fo, arrayp (runOpts, run, RUNOPT), cs ? TRUE : FALSE, where) ;

	  saConfigOneFile (pp, arrayp (rcs, nn - 1, RC), run, runStats, cols[0], cs, &fo, where) ;
	} 
      if (! nn)
	saUsage (hprintf (h, "No sequence file in the file -I %s", pp->inConfigFileName), 0, 0) ;
    }
  saConfigRunPar (pp, runOpts) ;
  
  pp->nFiles = arrayMax (rcs) ;
  printf ("Found %d sequence file%s\n", arrayMax (rcs), arrayMax (rcs) > 1 ? "s" : "") ;
  ac_free (h) ;
  return rcs ;
} /* saConfigGetRuns */

/*************************************************************************************/
/*************************************************************************************/
/* Run parameters: adaptors, isRna, errCost, minAli
 *
 * There is one RUNPAR record per run, hence the runs aligned together do not interfere
 *   saRunParInit    : registers the choices of the user, before the threads are launched
 *   saRunParWait    : the pilot, chosen in loadRegulator, receives the choices of the user or the defaults and proceeds,
 *                     all the other blocks of the run wait, even if the user imposed some of the parameters
 *   saRunParPublish : called once by the pilot, all the parameters are fixed in a single step
 * As a result, all the blocks of a run always use the same parameters
 */

static pthread_mutex_t runParMutex = PTHREAD_MUTEX_INITIALIZER ;
static pthread_cond_t runParCond = PTHREAD_COND_INITIALIZER ;
static Array runPars = 0 ;       /* RUNPAR */

void saRunParInit (Array users)
{
  pthread_mutex_lock (&runParMutex) ;
  runPars = arrayHandleCopy (users, 0) ;
  pthread_mutex_unlock (&runParMutex) ;
} /* saRunParInit */

/*********************************************************************/

void saRunParDestroy (void)
{
  pthread_mutex_lock (&runParMutex) ;
  ac_free (runPars) ;
  pthread_mutex_unlock (&runParMutex) ;
} /* saRunParDestroy */

/*********************************************************************/

int saStrandFromName (const char *nam)
{
  if (nam && ! strcasecmp (nam, "forward")) return 1 ;
  if (nam && ! strcasecmp (nam, "reverse")) return -1 ;
  if (nam && ! strcasecmp (nam, "unstranded")) return 2 ;
  return 0 ;
} /* saStrandFromName */

/*********************************************************************/
/* Strand of a run, called while exporting the run, when all its reads are aligned
 * The choice of the user prevails, otherwise we count the introns supported by the reads
 *    gt_ag > 60% : forward,  gt_ag < 40% : reverse,  otherwise, or if there are too few introns, unstranded
 * This is the only place where these limits are defined
 *   they are valid for the introns, the coverage plots and the gene expression
 */
int saRunStrand (const PP *pp, int run)
{
  RUNPAR rp ;

  saRunParGet (run, &rp) ;
  if (rp.strand)
    return rp.strand == 2 ? 0 : rp.strand ;

  if (run >= 0 && run < arrayMax (pp->runStats))
    {
      long int np = arr (pp->runStats, run, RunSTAT).gt_ag_Support ;
      long int nm = arr (pp->runStats, run, RunSTAT).ct_ac_Support ;

      if (100 * np > 60 * (np + nm) && np > 3)
	return 1 ;
      if (100 * np < 40 * (np + nm) && nm > 3)
	return -1 ;
    }
  return 0 ;
} /* saRunStrand */

/*********************************************************************/

BOOL saRunParGet (int run, RUNPAR *rp)
{
  memset (rp, 0, sizeof (RUNPAR)) ;
  pthread_mutex_lock (&runParMutex) ;
  if (runPars && run >= 0 && run < arrayMax (runPars))
    *rp = arr (runPars, run, RUNPAR) ;
  pthread_mutex_unlock (&runParMutex) ;
  return rp->isSet ;
} /* saRunParGet */

/*********************************************************************/

void saRunParWait (BB *bb, RUNPAR *rp)
{
  RUNPAR *up ;
  
  pthread_mutex_lock (&runParMutex) ;
  if (! runPars || bb->run < 0 || bb->run >= arrayMax (runPars))
    messcrash ("Bad call to saRunParWait run = %d", bb->run) ;
  up = arrp (runPars, bb->run, RUNPAR) ;

  while (! up->isSet && ! bb->isPilot)
    pthread_cond_wait (&runParCond, &runParMutex) ;
  if (up->isSet)
    bb->isPilot = FALSE ;
  *rp = *up ;
  pthread_mutex_unlock (&runParMutex) ;
} /* saRunParWait */

/*********************************************************************/
/* the first call fixes the parameters of the run, on return *rp contains these parameters */
void saRunParPublish (BB *bb, RUNPAR *rp)
{
  RUNPAR *up ;

  pthread_mutex_lock (&runParMutex) ;
  up = arrp (runPars, bb->run, RUNPAR) ;
  if (! up->isSet)
    {
      *up = *rp ;
      up->isSet = TRUE ;
      pthread_cond_broadcast (&runParCond) ;
    }
  *rp = *up ;
  bb->isPilot = FALSE ;
  pthread_mutex_unlock (&runParMutex) ;
} /* saRunParPublish */

/*********************************************************************/
/* Limit on the aligned length, and on the score without the class bonus, in the alignments on the short targets,
 * and, in a short-read library, also on the long targets
 *
 *   A read of length ln has 2 * (ln - m + 1) * targetLength / 4^m matches of length m expected by chance,
 *   return the smallest m, at least SHORTREADMIN, such that this number is below SHORTCHANCEMAX.
 *   It depends on the cumulated length of the targets, and on the length of the read: a 14 bases read may be aligned
 *   if it matches exactly, but in a longer read a match over 14 bases may be due to chance
 *
 *   i.e. in a 22 bases read: 14 on 0.1 Mb of short targets, 15 on 0.25 Mb, 16 on 1 Mb, 21 on the human genome
 *
 * --shortMinAli prevails on the short targets
 */
#define SHORTCHANCEMAX 0.01
int saShortMinAli (const PP *pp, int ln, BOOL isShort)
{
  double z = 2.0 * (isShort ? pp->shortLength : pp->longLength) / SHORTCHANCEMAX ;
  int m ;

  if (isShort && pp->shortMinAli > 0)
    return pp->shortMinAli ;
  for (m = 0 ; m < 31 && (m < SHORTREADMIN || z * (ln > m ? ln - m + 1 : 1) > 1) ; m++)
    z /= 4 ;
  return m ;
} /* saShortMinAli */

/*********************************************************************/
/* Limits on the entropy, in equivalent bases, see oligoEntropy: a random sequence of 22 bases has an entropy of about 18,
 * (AC)n has an entropy of 5, and a polyA of 0
 *   An A-rich sequence has many matches in the genome, whatever its length, the limits on the length cannot reject them
 *   default: half of minAli, or of the length ln of the read if it is shorter, --minEntropy prevails
 *
 * saMinEntropy : limit on the aligned part of a read, given the limit minAli of this target
 * saReadMinEntropy : limit on the whole read, it is dropped if it cannot be aligned on any target, so consider the smallest minAli
 *   minAli is the limit on the long targets, zero in the first pass of the pilot block
 */
int saMinEntropy (const PP *pp, int minAli, int ln)
{
  int m = pp->minEntropy >= 0 ? pp->minEntropy : (minAli > 0 ? minAli/2 : 5) ;

  return 2 * m < ln ? m : ln/2 ;
} /* saMinEntropy */

int saReadMinEntropy (const PP *pp, int minAli, int ln)
{
  if (minAli > 0 && pp->shortLength)
    {
      int m = saShortMinAli (pp, ln, TRUE) ;
      if (m < minAli || ! pp->longLength)
	minAli = m ;
    }
  return saMinEntropy (pp, minAli, ln) ;
} /* saReadMinEntropy */

/*********************************************************************/
/* Limits of an ordinary library, chosen by the pilot block, the choices of the user are never modified
 *   In the pilot block, any alignment as long as a seed is accepted, because we do not yet know the nature of the library.
 *   A read foreign to the targets often has such a match by chance. If they were counted, a library with many foreign reads
 *   would have a very low average aligned length, hence a very low minAli, which would accept these matches in the whole run
 *
 *   A read of length ln has about 2 * ln * targetLength / 4^m chance matches of length m
 *   Let m0 be the smallest length such that this number is below CHANCEMAX, say 19 for a bacteria, 23 in human if ln = 100
 *   An alignment is significant if it covers the whole read, or if its score, without the class bonus, is at least m0
 *   The short targets have their own limit in all libraries, see saShortMinAli, the limits set here only concern the long targets
 *
 * minScore : m0
 * minAli   : half the average length of the significant alignments, at least m0, at most MINALIMAX
 * *nBasesp, *nErrp : number of bases and errors in the significant alignments
 */
#define CHANCEMAX 0.01
#define MINALIMAX 30
void saPilotLimits (const PP *pp, BB *bb, RUNPAR *rp, long int *nBasesp, long int *nErrp)
{
  long int ii, iMax = bb->aligns ? bigArrayMax (bb->aligns) : 0 ;
  long int nReads = 0, nBases = 0, nErr = 0, nLong = 0 ;
  ALIGN *ap = iMax ? bigArrp (bb->aligns, 0, ALIGN) : 0 ;
  PSD *p = &(bb->runStat.p) ;
  double ln = (p->nClippedBase1 + p->nClippedBase2) / (p->nReads + .000001) ; /* average read length */
  double z = 2 * ln * (pp->longLength + pp->shortLength) / CHANCEMAX ;
  int m0 = 0, minAli, oldRead = 0 ;

  while (z > 1) { z /= 4 ; m0++ ; }
  if (m0 < pp->seedLength)
    m0 = pp->seedLength ;
  for (ii = 0 ; ii < iMax ; ii++, ap++)
    { /* the alignments of a read are consecutive, count each read once */
      if (! ap->read || ap->read == oldRead || ap->chain <= 0 || ap->chainScore <= 0)
	continue ;
      oldRead = ap->read ;
      BOOL isShort = ISSHORTCLASS (ap->targetClass) ;
      int readLength = arrayMax (arr (bb->dnas, ap->read, Array)) ;
      if (ap->chainAli >= readLength ||
	  ap->chainAli - bb->errCost * ap->chainErr >= (isShort ? saShortMinAli (pp, readLength, TRUE) : m0)
	  )
	{
	  int mult = bb->multiplicity ? arr (bb->multiplicity, ap->read, int) : 1 ;
	  nBases += mult * ap->chainAli ;
	  nErr += mult * ap->chainErr ;
	  if (! isShort)
	    { nReads += mult ; nLong += mult * ap->chainAli ; }
	}
    }
  *nBasesp = nBases ;
  *nErrp = nErr ;

  minAli = nReads ? nLong / (2 * nReads) : ln / 2 ;
  if (minAli > MINALIMAX)
    minAli = MINALIMAX ;
  if (minAli < m0)
    minAli = m0 ;
  rp->minAli[0] = pp->minAli > 0 ? pp->minAli : minAli ;
  rp->minScore[0] = pp->minScore > 0 ? pp->minScore : m0 ;
  rp->minAli[1] = rp->minScore[1] = saShortMinAli (pp, ln, TRUE) ; /* only used in the reports */
} /* saPilotLimits */

/*********************************************************************/
/* Parameters of a short-read library, i.e. micro-RNAs, the choices of the user are never modified
 *   errCost 4 : otherwise the mismatches close to the ends of a 22 bases read would be clipped
 *   minAli, minScore: the usual limits would reject all the micro-RNAs, here they depend on the length of each read, see saShortMinAli
 *     the values registered here, for a 22 bases read, are only used in the reports
 */
void saRunParShort (const PP *pp, RUNPAR *rp)
{
  rp->shortMode = TRUE ;
  rp->errCost = pp->userErrCost ? pp->userErrCost : 4 ;
  if (rp->isRna != 2 && rp->isRna != -2)
    rp->isRna = 1 ;
  for (int i = 0 ; i < 2 ; i++)
    {
      int m = saShortMinAli (pp, 22, i ? TRUE : FALSE) ;
      rp->minAli[i] = ! i && pp->minAli > 0 ? pp->minAli : m ;
      rp->minScore[i] = ! i && pp->minScore > 0 ? pp->minScore : m ;
    }
  /* the shortest read which may be aligned, if it matches exactly */
  for (rp->minLength = SHORTREADMIN ; rp->minLength < saShortMinAli (pp, rp->minLength, TRUE) ; )
    rp->minLength++ ;
  if (pp->userMinLength > 0)
    rp->minLength = pp->userMinLength ;
  if (rp->minLength < SHORTSEEDLENGTH)
    rp->minLength = SHORTSEEDLENGTH ;
} /* saRunParShort */

/*************************************************************************************/
/*************************************************************************************/
/*********************************************************************/
/*********************************************************************/

/* An index may be incomplete, for example if its copy was interrupted
 * stop, rather than silently export wrong results
 */
static void saIndexIsIncomplete (PP *pp, const char *fNam, long int nExpected, long int nFound, const char *what)
{
  messcrash ("\nThe index %s is incomplete: file %s is missing or truncated, expected %ld %s, found %ld\n Please copy again the whole directory or run again --createIndex\n"
	     , pp->indexName
	     , fNam
	     , nExpected
	     , what
	     , nFound
	     ) ;
} /* saIndexIsIncomplete */

/*********************************************************************/
/* number of gene segments, or of known introns, in the binary file fNam of the index, zero if there is no such file */
long int saIndexCountGBX (PP *pp, const char *fNam)
{
  struct stat st ;
  const char *cp = filName (pp->indexName, fNam, "rb") ;

  return cp && ! stat (cp, &st) ? st.st_size / sizeof (GBX) : 0 ;
} /* saIndexCountGBX */

/*********************************************************************/
/* check the completeness of the target index directory
 * The file seedLength, written last in saTargetIndexCreate, contains the parameters of the index
 * and the number of index files, gene segments, and known introns that we must find
 */
int saConfigCheckTargetIndex (PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  BOOL ok = TRUE ;
  int NN = 0, nIndex = 0 ;
  char *cp ;

  if (1)
    {
      char *fNam = filName (pp->indexName, "/seedLength", "r") ;
      BOOL ok = FALSE ;
      int maxTargetRepeats = pp->maxTargetRepeats ;
      ACEIN ai = 0 ;

      if (! fNam) /* otherwise aceInCreate would read stdin and wait forever */
	messcrash ("\nThe file %s/seedLength is missing, please run again --createIndex\n", pp->indexName) ;
      fNam = strnew (fNam, h) ;
      ai = aceInCreate (fNam , 0, h) ;
      if (ai && aceInCard (ai))
	{
	  int nSegments = 0, nIntrons = 0 ;
	  char *cp = aceInWord (ai) ;
	  if (! cp || strcmp (cp, INDEXVERSION))
	    messcrash ("\nThis index is from a previous version of the program, please run again --createIndex", cp ? cp : "NULL") ;
	  aceInStep (ai, '\t') ;
	  ok = aceInInt (ai, &(pp->seedLength)) ;
	  aceInStep (ai, '\t') ;
	  ok = ok && aceInInt (ai, &(pp->tStep)) ;
	  aceInStep (ai, '\t') ;
	  ok = ok && aceInInt (ai, &(pp->maxTargetRepeats)) ;
	  if (maxTargetRepeats > 0  && pp->maxTargetRepeats > maxTargetRepeats)
	    pp->maxTargetRepeats = maxTargetRepeats ;
	  if (! pp->wiggle_step)
	    pp->wiggle_step = 10 ;
	  aceInStep (ai, '\t') ; aceInWord (ai) ; /* wiggle_step, not used */
	  aceInStep (ai, '\t') ; aceInWord (ai) ; /* genome length, not used */
	  aceInStep (ai, '\t') ;
	  if (aceInInt (ai, &nIndex)) /* these columns were added on 2026_12_31, they are missing in older indexes */
	    {
	      aceInStep (ai, '\t') ;
	      if (aceInInt (ai, &nSegments) && nSegments != saIndexCountGBX (pp, "/geneBoxes.sortali"))
		saIndexIsIncomplete (pp, "geneBoxes.sortali", nSegments, saIndexCountGBX (pp, "/geneBoxes.sortali"), "gene segments") ;
	      if (nSegments && ! filName (pp->indexName, "/geneNames.sortali", "rb"))
		saIndexIsIncomplete (pp, "geneNames.sortali", 1, 0, "file") ;
	      aceInStep (ai, '\t') ;
	      if (aceInInt (ai, &nIntrons) && nIntrons != saIndexCountGBX (pp, "/knownIntrons.sortali"))
		saIndexIsIncomplete (pp, "knownIntrons.sortali", nIntrons, saIndexCountGBX (pp, "/knownIntrons.sortali"), "introns") ;
	    }
	}
      if (! ok)
	messcrash ("Cannot read the index file %s", fNam) ;
    }

  /* the files are numbered 0 to nIndex - 1, in older indexes nIndex is not known, we count the files */
  while ((! nIndex || NN < nIndex) && (cp = filName (pp->indexName, hprintf (h, "/cws.sortali.%d", NN), "rb")))
    {
      NN++ ;
      if (NN == 1)
	{
	  char *cq = cp + strlen(cp) - 2 ;
	  *cq = 0 ;
	  pp->tFileBinaryCwsName = strnew (cp, pp->h) ;
	}
    }
  if (nIndex && NN != nIndex)
    messcrash ("\nThe index %s is incomplete: file cws.sortali.%d is missing, expected %d files, cws.sortali.0 to cws.sortali.%d\n Please copy again the whole directory or run again --createIndex\n"
	       , pp->indexName, NN, nIndex, nIndex - 1) ;
  if (NN != 1 && NN != 2 && NN != 4 && NN != 8 && NN != 16 && NN != 32 && NN != 64)
    messcrash ("The number of indexes NN=%d must be  a power of 2, say 1 2 4 8 ...", NN) ;

  if (1)
    {
      BOOL hasShort = FALSE ;  /* some short targets are declared in IDX/tConfig */
      for (int ii = 0 ; pp->tArray && ii < arrayMax (pp->tArray) ; ii++)
	if (ISSHORTCLASS (arrp (pp->tArray, ii, TC)->targetClass))
	  hasShort = TRUE ;
      cp = hasShort ? filName (pp->indexName, "/cwsShort.sortali", "rb") : 0 ;
      if (cp)
	pp->tFileBinaryCwsShortName = strnew (cp, pp->h) ;
      else if (hasShort)
	saIndexIsIncomplete (pp, "cwsShort.sortali", 1, 0, "file") ;
    }

  cp = filName (pp->indexName, "/dna.sortali", "rb") ;
  if (cp)
    pp->tFileBinaryDnaName = strnew (cp, pp->h) ;
  else
    ok = FALSE ;
  cp = filName (pp->indexName, "/dnaR.sortali", "rb") ;
  if (cp)
    pp->tFileBinaryDnaRName = strnew (cp, pp->h) ;
  else
    ok = FALSE ;



  cp = filName (pp->indexName, "/ids.sortali", "rb") ;
  if (cp)
    pp->tFileBinaryIdsName = strnew (cp, pp->h) ;
  else
    ok = FALSE ;
  cp = filName (pp->indexName, "/coords.sortali", "rb") ;
  if (cp)
    pp->tFileBinaryCoordsName = strnew (cp, pp->h) ;
  else
    ok = FALSE ;
  if (!ok)
    saUsage ("Some of the target binary index files are missing, please run sortalign --createIndex <indexName> ", 0, 0) ;
  
  if (!pp->iStep)   /* pp->tStep is always even */
    pp->iStep = (pp->tStep > 1 ? pp->tStep / 1 : 1) ;  // was tStep/2 but this is negative on iRefSeq

  ac_free (h) ;
  return NN ;
} /* saConfigCheckTargetIndex */

/*********************************************************************/
/*********************************************************************/
