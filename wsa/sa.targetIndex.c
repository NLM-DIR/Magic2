/*
 * sa.targetIndex.c

 * This module is part of the sortalign package
 * A new RNA aligner with emphasis on parallelisation by multithreading and channels, and memory locality
 * Authors: Jean Thierry-Mieg, Danielle Thierry-Mieg and Greg Boratyn, NCBI/NLM/NIH
 * Created April 18, 2025

 * This is public.


 * This module implements all operations related
 * to the creation, writing and reading of the target index
*/

/* #define ARRAY_CHECK */
#include "sa.h"


#ifdef USE_GPU
#include "sa.gpusort.h"
#endif

#ifdef USE_TORCH
#include "../wsa_torch/sa.torch.h"
#endif

/**************************************************************/
/* there are just 400 miRNAs so we search them via a hash table */

static void saTargetParseMatureMiRNA (PP *pp)
{
#ifdef JUNK  
  AC_HANDLE h = ac_new_handle () ;
  char *fNam = hprintf (h, "%s/miRNA.mature.fasta", pp->indexName) ;
  char *cr = filName (fNam, 0, "r") ;
  if (cr)
    {
      ACEIN ai= aceInCeate (cr, 0, h) ;
      pp->matureNamDict = dictHandleCreate (1024, pp->h) ;
      pp->matureSeqDict = dictHandleCreate (1024, pp->h) ;

      while (aceInCard (ai))
	{
	  char *cp = aceInWord (ai) ;
	  int nam = 0, seq = 0 ;
	  if (*cp == '>')
	    {
	      dictAdd (pp->matureNameDict, cp, &nam) ;
	      if (aceInCard (ai))
		{
		  cp = aceInWord (ai) ;
		  dictAdd (pp->matureSeqDict, cp, &seq) ;
		  array (pp->matureSeq2Nam, seq, int) = nam ;
		}
	    }
	}
    }
  ac_free (h) ;
#endif
} /* saTargetParseMatureMiRNA */

/*************************************************************************************/
/* if --createIndex, check the existence of the target files
 * identify their absolute file names
 * associate each file to a target class and to its optional parameters
 */
Array saTargetParseConfig (PP *pp)
{
  const char *tConfigFileName = pp->createIndex ? pp->tConfigFileName : hprintf (pp->h, "%s/tConfig", pp->indexName) ;
  Array tcs = arrayHandleCreate (64, TC, pp->h) ;
  TC *tc = 0 ;
  int nn = 0 ;

  saTargetParseMatureMiRNA (pp) ;
  if (pp->tFileName)
    {
      char *cr ;
      const char *cp = pp->tFileName ;
      cr = filName (cp, 0, "r") ;
      if (! cr)
	messcrash ("\nCannot open the target file -t %s\n", cp) ;
      tc = arrayp (tcs, nn++, TC) ;
      tc->fileName = strnew (cr, pp->h) ;
      tc->targetClass = 'G' ;
      
      tc->format = FASTA ; /* default */
      if (strstr (tc->fileName, ".fasta")) tc->format = FASTA ;
      if (strstr (tc->fileName, ".fna")) tc->format = FASTA ;
      if (strstr (tc->fileName, ".fa")) tc->format = FASTA ;

      /* user can override the defaults */
      if (pp->raw) tc->format = RAW ;
      if (pp->fasta) tc->format = FASTA ;
    }
  else if (tConfigFileName)
    {
      AC_HANDLE h = ac_new_handle () ;
      DICT *fDict = dictHandleCreate (64, h) ;
      ACEIN ai = aceInCreate (tConfigFileName, 0, h) ;
      int nn = 0, line = 0 ;

      while (aceInCard (ai))
	{
	  char cc, *cq, *cr, *cp = aceInWord (ai) ;
	  
	  line++ ;
	  if (! cp || ! *cp || *cp == '#')
	    continue ;
	  /* target class */
	  if (!cp || !*cp || *cp == '#')
	    continue ;
	  cc = *cp ;
	  if (!(cc >= 'A' && cc <= 'Z') && ! ISSHORTCLASS (cc)) cc = 0 ; /* lower-case classes are short targets */
	  if (cp[1]) cc = 0 ;
	  if (! cc)
	    messcrash ("\n\nThe target class must be specified as a single character, A-Z or a-z for the short targets, not %s,  at line %d of-T target config file %s\n Please try sortalign --help\n"
		       , cp
		       , line
		       , tConfigFileName
		       ) ;
	  if (0 && ! strchr ("GMCREBVA", cc))
	    messcrash ("\n\nThe target class must be specified as a single character [GMCREBVA], not %c,  at line %d of -T target config file %s\n Please try sortalign --help\n"
		       , cc
		       , line
		       , tConfigFileName
		       ) ;
	    
	  tc = arrayp (tcs, nn++, TC) ;
	  tc->targetClass = cc ;
	  /* file names */
	  aceInStep (ai, '\t') ;
	  cp = aceInWord (ai) ;
	  if (!cp || !*cp || *cp == '#')
	    messcrash ("\nNo file name at line %d of file -T %s\n try sortalign --help\n"
		       , line
		       , tConfigFileName
		       ) ;
	  /* the original files are only needed while creating the index
	   * the aligner only reads the files inside the index directory, so the original files may be moved, zipped or removed
	   */
	  cr = pp->createIndex ? filName (cp, 0, "r") : cp ;
	  if (! cr)
	    messcrash ("\nCannot open the target file %s\n at line %d of file -T %s\n try sortalign --help\n"
		       , cp
		       , line
		       , tConfigFileName
		       ) ;
	  if (! dictAdd (fDict, cr, 0))
	    messcrash ("\nDuplicate target file name %s\n at line %d of file -T %s\n try sortalign --help\n"
		       , cr
		       , line
		       , tConfigFileName
		       ) ;
	  tc->fileName = strnew (cr, pp->h) ;
	  tc->format = FASTA ; /* default */
	  if (cc == 'A')
	    {
	      if (strstr (cp, ".introns"))
		tc->format = INTRONS ;
	      else if (strstr (cp, ".gff") || strstr (cp, ".gtf"))
		tc->format = GFF ;
	      else
		messcrash ("\n\nThe Introns must be specified via a .gtf or a .gff file.\n try sortalign --help\n"
			   , cp
			   , line
			   , tConfigFileName
		       ) ;
	    }
	  /* options */
	  aceInStep (ai, '\t') ;
	  cp = aceInWord (ai) ;
	  
	  while (cp)
	    {
	      if (*cp == '#')
		break ;
	      cq = strchr (cp, ',') ;
	      if (cq)
		*cq++ = 0 ;
	      char dummy ;
	      if (! strcasecmp (cp, "fasta")) tc->format = FASTA ;
	      else if (! strncasecmp (cp, "bonus=", 6)) /* overrules the default bonus of the class */
		{
		  if (sscanf (cp + 6, "%d%c", &(tc->bonus), &dummy) != 1)
		    messcrash ("\nBad option %s, expecting bonus=<int>, i.e. bonus=2 or bonus=-3\n at line %d of file -T %s\n"
			       , cp
			       , line
			       , tConfigFileName
			       ) ;
		  if (cc == 'A')
		    messcrash ("\nOption %s has no meaning for an annotation file\n at line %d of file -T %s\n"
			       , cp
			       , line
			       , tConfigFileName
			       ) ;
		  tc->hasBonus = TRUE ;
		  for (int ii = 0 ; ii < nn - 1 ; ii++)
		    {
		      TC *tc2 = arrp (tcs, ii, TC) ;
		      if (tc2->targetClass == cc && tc2->hasBonus && tc2->bonus != tc->bonus)
			messcrash ("\nThe bonus must be the same for all the files of class %c, found %d and %d\n at line %d of file -T %s\n"
				   , cc
				   , tc2->bonus, tc->bonus
				   , line
				   , tConfigFileName
				   ) ;
		    }
		}
	      else if (! strncasecmp (cp, "size=", 5)) /* exported by the index constructor which ignores this value */
		sscanf (cp + 5, "%ld", &(tc->size)) ;
	      else if (*cp)
		fprintf (stderr, "Warning: unknown option %s ignored, at line %d of file %s\n"
			 , cp
			 , line
			 , tConfigFileName
			 ) ;
	      cp = cq ;
	      if (! cp || ! *cp) /* accept a space after the coma */
		{ aceInStep (ai, '\t') ; cp = aceInWord (ai) ; }
	    }
	} 
      ac_free (h) ;
    }
  printf ("Found %d target files\n", arrayMax (tcs)) ;
  return tcs ;
} /* saTargetParseConfig */    

/**************************************************************/

void saDictMapRead (DICT *dict, const char *fNam)
{
  AC_HANDLE h = ac_new_handle () ;
  int ln, k ;
  int iMax = 0 ;
  int nn = 0 ;
  BigArray seqIds = 0 ;
  char *cp ;

  seqIds = bigArrayMapRead (fNam, char, TRUE, h) ; /* memory map the words */

  nn = 0 ; ln = 255 ;
  cp = bigArrayp (seqIds, nn, char) ;
  sscanf (cp, "%d", &iMax) ;
  nn += ln + 1 ;
  if (iMax <= 0)
    messcrash ("Error in saDictMapRead iMax = %d : %s", iMax, cp) ;
  
  /* transfer the list of names */
  for (int i = 1 ; i <= iMax ; i++)
    {
      cp = bigArrayp (seqIds, nn, char) ; 
      ln = strlen (cp) ;
      k = 0 ;
      if (ln > 0)
	dictAdd (dict, cp, &k) ;
      if (k != i)
	messcrash ("Error in saDictMapRead at position i=%d k=%d : %s", i, k, cp) ;
      nn += ln + 1 ;
    }
  ac_free (h) ;

  return ;
} /* saDictMapRead */

/**************************************************************/

void saDictMapWrite (DICT *dict, const char *fNam)
{
  AC_HANDLE h = ac_new_handle () ;
  int ln ;
  int iMax = dictMax (dict) ;
  int nn = 0 ;
  BigArray seqIds = bigArrayHandleCreate (256 + 32 * iMax, char, h) ; /* wild guess */
  char *cp ;
  const char *cq ;

  nn = 0 ; ln = 255 ;
  cp = bigArrayp (seqIds, nn + ln, char) ; /* make room */
  cp = bigArrayp (seqIds, nn, char) ; 
  sprintf (cp, "%d", iMax) ;
  nn += ln + 1 ;

  /* transfer the list of names */
  for (int i = 1 ; i <= iMax ; i++)
    {
      cq = dictName (dict, i) ;
      ln = strlen (cq) ;
      cp = bigArrayp (seqIds, nn + ln, char) ; /* make room */
      cp = bigArrayp (seqIds, nn, char) ; 
      sprintf (cp, "%s", cq) ;
      nn += ln + 1 ;
    }
  bigArrayMapWrite (seqIds, fNam) ;
  ac_free (h) ;

  return ;
} /* saDictMapWrite */

/**************************************************************/
/**************************************************************/

static void storeTargetIndex (PP *pp, int tStep) 
{
  AC_HANDLE h = ac_new_handle () ;
  const char *fNam = 0 ;
  long int nn = 0 ;
  int NN = pp->nIndex ;
  BB *bbG = &(pp->bbG) ;
  const char *prefix = "" ;

  /* export the code words */
  for (int k = 0 ; k < NN ; k++)
    {
#ifdef USE_TORCH
      fNam = hprintf (h, "%s/%scwsN.%d", pp->indexName, prefix, k) ;
#else      
      fNam = hprintf (h, "%s/%scws.sortali.%d%s", pp->indexName, prefix, k, pp->noJump ? ".noJump" : "") ;
#endif      
      bigArrayMapWrite (bbG->cwsN[k], fNam) ;
      nn += bigArrayMax (bbG->cwsN[k]) ;

      if (bbG->cwsU && bbG->cwsU[k])
	{
	  fNam = hprintf (h, "%s/%scwsU.%d", pp->indexName, prefix, k) ;
	  bigArrayMapWrite (bbG->cwsU[k], fNam) ;
	}
      if (bbG->cwsP && bbG->cwsP[k])
	{
	  fNam = hprintf (h, "%s/%scwsP.%d", pp->indexName, prefix, k) ;
	  bigArrayMapWrite (bbG->cwsP[k], fNam) ;
	}
    }
  fprintf (stderr, "genomeCreateBinary exported %ld seed records\n", nn) ;
  if (bbG->cwsShort)
    {
      fNam = hprintf (h, "%s/%scwsShort.sortali", pp->indexName, prefix) ;
      bigArrayMapWrite (bbG->cwsShort, fNam) ;
      fprintf (stderr, "genomeCreateBinary exported %ld seed records of length %d for the short targets\n", bigArrayMax (bbG->cwsShort), SHORTSEEDLENGTH) ;
    }

  /* export the global DNA */
  fNam = hprintf (h, "%s/%sdna.sortali", pp->indexName, prefix) ;
  bigArrayMapWrite (bbG->globalDna, fNam) ;
  fprintf (stderr, "genomeCreateBinary exported %ld target bases\n", bigArrayMax (bbG->globalDna)) ;

  /* export the complement of the global DNA */
  fNam = hprintf (h, "%s/%sdnaR.sortali", pp->indexName, prefix) ;
  bigArrayMapWrite (bbG->globalDnaR, fNam) ;
  fprintf (stderr, "genomeCreateBinary exported %ld complemented bases\n", bigArrayMax (bbG->globalDnaR)) ;

  /* memory map the coordinates */
  fNam = hprintf (h, "%s/%scoords.sortali", pp->indexName, prefix) ;
  bigArrayMapWrite (bbG->dnaCoords, fNam) ;
  fprintf (stderr, "genomeCreateBinary exported %ld coordinates\n", bigArrayMax (bbG->dnaCoords)) ;

  /* memory map the sequence identifiers (chromosome names) */
  fNam = hprintf (h, "%s/%sids.sortali", pp->indexName, prefix) ;
  saDictMapWrite (bbG->dict, fNam) ;
  fprintf (stderr, "genomeCreateBinary exported %d identifiers\n", dictMax (bbG->dict)) ;

  ac_free (h) ;
} /* storeTargetIndex */

/**************************************************************/
/* Automatic properties of the target classes, they only depend on the letter and on the cumulated length of the class
 * They are chosen once, while creating the index, and exported in column 3 of the file IDX/tConfig
 *   the aligner reads them in saTargetClassBonusRead
 * The user may overrule the bonus of a class by adding bonus=<int> in column 3 of the -T tConfig file
 *
 * A class is small if it does not exceed SMALLCLASSMAX = 8 Mb. The genome G is never small.
 *   A small class is a set of examplars: rRNA, repeats, spike-ins, micro-RNA...
 *   its seeds are never masked, see GenomeAddSkips
 *
 * The bonus corrects the competition with the many degenerate copies present in the genome
 * It is given in units of errCost
 *   G        :  0
 *   B V      : -3   contaminants: Bacteria, Virus
 *   M C      :  1   Mitochondria, Chloroplast
 *   a-z      :  1   short targets
 *   other    :  2   if the class is small, whatever the letter, otherwise 0
 */
static void saTargetClassInit (PP *pp, const BB *bbG)
{
  Array tcs = pp->tArray ;
  long int ln[256] ;
  int nn[256] ;

  memset (ln, 0, sizeof (ln)) ;
  memset (nn, 0, sizeof (nn)) ;
  for (int ii = 1 ; ii <= dictMax (bbG->dict) && ii < arrayMax (bbG->dnas) ; ii++)
    {
      int tc = *(const unsigned char *) dictName (bbG->dict, ii) ;
      Array dna = arr (bbG->dnas, ii, Array) ;
      if (dna)
	{ nn[tc]++ ; ln[tc] += arrayMax (dna) ; }
    }

  fprintf (stderr, "\n# Target class\tSequences\tBases\tSize\tBonus (x errCost)\tBonus chosen by\n") ;
  for (int tc = 0 ; tc < 256 ; tc++)
    {
      BOOL isSmall = (nn[tc] && tc != 'G' && ln[tc] <= SMALLCLASSMAX) ? TRUE : FALSE ;

      pp->smallClass[tc] = isSmall ;
      switch (tc)
	{
	case 'G':
	  pp->bonus[tc] = 0 ;
	  break ;
	case 'B':
	case 'V':
	  pp->bonus[tc] = -3 ;
	  break ;
	case 'M':
	case 'C':
	  pp->bonus[tc] = 1 ;
	  break ;
	default:
	  if (tc >= 'a' && tc <= 'z')
	    pp->bonus[tc] = 1 ;
	  else
	    pp->bonus[tc] = isSmall ? 2 : 0 ;
	  break ;
	}

      BOOL isUser = FALSE ;
      for (int ii = 0 ; ii < arrayMax (tcs) ; ii++)
	{ /* the user may overrule the default */
	  TC *up = arrp (tcs, ii, TC) ;
	  if (up->targetClass == tc && up->hasBonus)
	    { pp->bonus[tc] = up->bonus ; isUser = TRUE ; }
	}
      if (nn[tc])
	fprintf (stderr, "%c\t%d\t%ld\t%s\t%d\t%s\n"
		 , tc, nn[tc], ln[tc], isSmall ? "small" : "large", pp->bonus[tc], isUser ? "user" : "default") ;
    }

  /* register the bonus of each file, to be exported in IDX/tConfig */
  for (int ii = 0 ; ii < arrayMax (tcs) ; ii++)
    {
      TC *up = arrp (tcs, ii, TC) ;
      if (up->targetClass != 'A')
	{ up->bonus = pp->bonus[(int)up->targetClass] ; up->hasBonus = TRUE ; }
    }
} /* saTargetClassInit */

/**************************************************************/
/* Called by the aligner: use the bonus chosen by the index constructor, as reported in column 3 of the file IDX/tConfig */
void saTargetClassBonusRead (PP *pp)
{
  Array tcs = pp->tArray ;

  memset (pp->bonus, 0, sizeof (pp->bonus)) ;
  for (int ii = 0 ; ii < arrayMax (tcs) ; ii++)
    {
      TC *tc = arrp (tcs, ii, TC) ;
      if (tc->targetClass == 'A')
	continue ;
      if (! tc->hasBonus)
	messcrash ("\nMissing option bonus=<int> in column 3 of file %s/tConfig, for the target %c\t%s\n Please run again --createIndex\n"
		   , pp->indexName
		   , tc->targetClass
		   , tc->fileName
		   ) ;
      pp->bonus[(int)tc->targetClass] = tc->bonus ;
    }
} /* saTargetClassBonusRead */

/**************************************************************/
/* Limit the number of copies of the repeated seeds, then add the skips
 *
 * The copies are counted separately in each class, otherwise the rRNA examplars
 * would be masked by the many copies of the rRNA present in the genome
 *   large class : a seed with over maxTargetRepeats copies is masked
 *   small class : a seed is never masked, but we only keep its first SMALLCLASSCOPIES copies.
 *       The seeds are sorted by target, hence successive seeds of a read select the same targets
 *       In the index of the short targets, kk == -1, the seeds are so short that they are often repeated by chance
 *         hence we keep up to maxTargetRepeats copies
 *   contaminants (B, V, negative bonus) : in addition, they lose all the seeds masked in the genome
 *       or present in a class with a positive bonus, since bacterial sequences are often contaminated by human repeats
 *
 * The number of copies is stored in cw->intron and used as a weight by the aligner
 */
static BigArray GenomeAddSkips (const PP *pp, BigArray cws, BB *bb, int kk)
{
  long int iMax ; 
  long int jMax ; 
  long int i, jj ;
  AC_HANDLE h = bb->h ;
  int maxRepeats = pp->maxTargetRepeats ;
  unsigned int intronMask = (0x1U << 31) ;    
  BigArray aa ;
  CW *up, *vp, *wp, *upMax ;
  unsigned int wordMax = 0xffffffff ;

#ifdef USE_TORCH
  if (kk == -1) return 0 ;
#endif
  if (! maxRepeats)
    maxRepeats = (0x1 << 20) ; // 1 mega 

  /* remove highly repeated words and register number of repeats */
  if (bigArrayMax (cws))
    {
      long int ks[21], cumul = 0 ;
      int cnt[256], seen[256] ;
      int keep = (kk == -1 || maxRepeats < SMALLCLASSCOPIES) ? maxRepeats : SMALLCLASSCOPIES ;
      int tcMax = dictMax (pp->bbG.dict) + 1 ;
      unsigned char *tcs = halloc (tcMax, 0) ; /* class of each target */
      
      for (int ii = 1 ; ii < tcMax ; ii++)
	tcs[ii] = *(const unsigned char *) dictName (pp->bbG.dict, ii) ;
      up = bigArrp (cws, 0, CW) ;
      vp = bigArrp (cws, 0, CW) ; jj = 0 ;

      iMax = bigArrayMax (cws) ;
      upMax = up + iMax ;
      memset (ks, 0, sizeof(ks)) ;
      for (i = 0 ; i < iMax ; up++, i++)
	{
	  int m, n = 0, nPlus = 0 ;
	  wp = up ;
	  while (wp < upMax && wp->seed == up->seed)
	    wp++ ;
	  n = wp - up ;
	  if (n == 1) /* unique seed, the most frequent case */
	    {
	      if (!(up->intron & intronMask))
		up->intron = 1 ;
	      if (vp < up)
		*vp = *up ;
	      jj++ ; vp++ ;
	      ks[1]++ ;
	      continue ;
	    }
	  
	  /* count the copies in each class */
	  for (wp = up, m = 0 ; m < n ; wp++, m++)
	    {
	      int tc = tcs[wp->nam >> CW_SHIFT] ;
	      cnt[tc] = seen[tc] = 0 ;
	    }
	  cnt['G'] = 0 ;
	  for (wp = up, m = 0 ; m < n ; wp++, m++)
	    cnt[tcs[wp->nam >> CW_SHIFT]]++ ;
	  /* number of copies kept in the classes with a positive bonus */
	  for (wp = up, m = 0 ; m < n ; wp++, m++)
	    {
	      int tc = tcs[wp->nam >> CW_SHIFT] ;
	      if (pp->bonus[tc] > 0 && ++seen[tc] <= (pp->smallClass[tc] ? keep : maxRepeats))
		nPlus++ ;
	    }
	  
	  for (wp = up, m = 0 ; m < n ; wp++, m++)
	    seen[tcs[wp->nam >> CW_SHIFT]] = 0 ;
	  for (wp = up, m = 0 ; m < n ; wp++, m++)
	    {
	      int tc = tcs[wp->nam >> CW_SHIFT] ;
	      int nc = cnt[tc] ;
	      BOOL ok = TRUE ;

	      if (pp->smallClass[tc])
		{
		  if (++seen[tc] > keep) ok = FALSE ;
		  if (nc > keep) nc = keep ;
		}
	      else if (nc > maxRepeats)
		ok = FALSE ;
	      if (pp->bonus[tc] < 0)
		{
		  if (nPlus || cnt['G'] > maxRepeats) ok = FALSE ;
		  nc += cnt['G'] ;
		}
	      else if (pp->bonus[tc] == 0)
		nc += nPlus ;      /* down weight the genomic imitations of the examplars */

	      if (ok)
		{
		  if (!(wp->intron & intronMask))
		    wp->intron = nc < maxRepeats ? nc : maxRepeats ; /* the aligner drops the seeds above maxRepeats */
		  if (vp < wp)
		    *vp = *wp ;
		  jj++ ; vp++ ;
		}
	    }	      
	  up += n - 1 ; i += n - 1 ;
	  
	  if (n > 20) n = 20 ;
	  ks[n]++ ;
	}
      bigArrayMax (cws) = jj ;
      ac_free (tcs) ;

      if (0)
	{
	  AC_HANDLE h = ac_new_handle () ;
	  ACEOUT ao = aceOutCreate (pp->outFileName, ".repeated_16_mers_in_target", FALSE, h) ;
	  aceOutf (ao, "#N\tWord\tInstances\tCumul");
	  for (i = 1 ; i <= 20 ; i++)
	    {
	      cumul += i * ks[i] ;
	      aceOutf (ao, "\n%ld\t%ld\t%ld\t%ld", i, ks[i], i * ks[i], cumul) ;
	    }
	  aceOut (ao, "\n") ;
	  ac_free (h) ;
	}
    }
  iMax = bigArrayMax (cws) ;
  if (! iMax)
    {
      bigArray (cws, 0, CW).seed = 0 ; /* insure non void */
      aa = bigArrayHandleCopy (cws, h) ;
      return aa ;
    }
  
  BOOL noJump = pp->noJump ;
#ifdef USE_GPU
  noJump = TRUE ;
#endif
#ifdef USE_TORCH
  noJump = TRUE ;
#endif
  if (noJump)
    {
      aa = bigArrayHandleCopy (cws, h) ;
#ifdef USE_TORCH
      BigArray cwsU = bb->cwsU[kk] = bigArrayHandleCreate (iMax , unsigned int, h) ;
      BigArray cwsP = bb->cwsP[kk] = bigArrayHandleCreate (iMax + 1, unsigned int, h) ;
      unsigned int oldSeed = 0 ;
      unsigned int nU = 0 ;
      unsigned int nUMax = (0x1 << 31) ;
      up = bigArrp (cws, 0, CW) ;
      for (long int ii = 0 ; ii < iMax ; ii++, up++)
	{
	  if (up->seed != oldSeed)
	    {
	      if (nU >= nUMax) messcrash ("the genomic index partition is larger than 1G, "
					  "please rerun with a larger -NN parameter "
					  "(now NN = %d)", pp->nIndex) ;
	      bigArray (cwsP, nU, unsigned int) = (unsigned int) ii ;
	      bigArray (cwsU, nU, unsigned int) = up->seed ;
	      nU++ ;
	      oldSeed = up->seed ;
	    }
	}
      bigArray (cwsP, nU, unsigned int) = (unsigned int) iMax ;  /* sentinel */
#endif
    }
  else
    {
      long int jMax0 = iMax + iMax/mstep1 + 1 ;
      aa = bigArrayHandleCreate (jMax0, CW, h) ;
      /* add skipping info */
      up = bigArrp (cws, 0, CW) ;
      vp = bigArrayp (aa, jMax0 - 1, CW) ; 
      vp = bigArrp (aa, 0, CW) ; jMax = 0 ;
      for (long int ii = 0 ; ii < iMax ; ii += mstep1)
	{
	  vp->intron = ii + mstep4 < iMax ? (up + mstep4)->seed : wordMax ;
	  vp->nam = ii + mstep3 < iMax ? (up + mstep3)->seed : wordMax ;
	  vp->pos = ii + mstep2 < iMax ? (up + mstep2)->seed : wordMax ;
	  vp->seed = ii + mstep1 < iMax ? (up + mstep1)->seed : wordMax ;
	  
	  vp++ ;
	  jMax++ ;

	  int k = iMax - ii ;
	  if (k > mstep1)
	    k = mstep1 ;
	  memcpy (vp, up, k * sizeof (CW)) ;
	  vp += k ; up += k ;
	  jMax += k ; 
	  if (jMax > jMax0)
	    messcrash ("add skipps error ") ;
	}
      bigArrayMax (aa) = jMax ;
    }

  return aa ;
} /* GenomeAddSkips */

/********************************************************************************************************************/

static void saParseTarget (const PP *pp, TC *tc, BB *bbG)
{
  AC_HANDLE h = ac_new_handle () ;
  Array dna = 0 ;
  DnaFormat format = tc->format ;
  const char *fileName = tc->fileName ;
  ACEIN ai = 0 ;
  vTXT txt = vtxtHandleCreate (h) ;
  int n = 0, nn = 0, line = 0 ;
  Array dnaBuf = arrayHandleCreate ((0x1 << 28), unsigned char, h) ;
    
  if (format != FASTA)
    messcrash ("Target sequence files must be provided in fasta format\n", fileName) ;
  
  ai = aceInCreate (fileName, 0, h) ;
  if (!ai)
    messcrash ("\ncannot read target file %s", fileName) ;
  aceInSpecial (ai, "\n") ;

  while (aceInCard (ai))
    {
      char *cp = aceInPos (ai) ;
      line++ ;
      if (!cp || ! *cp || *cp == '/' || *cp == '#')
	continue ;
      if (*cp == '>')
	{
	  char *cq = strpbrk (cp, " \t") ; if (cq) *cq = 0 ;
	  vtxtClear (txt) ;
	  vtxtPrintf (txt, "%c.%s", tc->targetClass, cp + 1) ;

	  if (nn) /* register previous dna */
	    {
	      Array dna ;
	      int iMax = arrayMax (dnaBuf) ;
	      dna = array (bbG->dnas, nn, Array) = arrayHandleCreate ((iMax + 1), unsigned char, bbG->h) ;
	      arrayMax (dna) = iMax ;
	      fprintf (stderr, "\t%d bases\n", iMax) ;
	      memcpy (arrp (dna, 0, unsigned char), arrp (dnaBuf, 0, unsigned char), iMax) ;
	      arrayMax (dnaBuf) = 0 ;
	    }
	  /* clip chromosome names on first space */
	  if (! dictAdd (bbG->dict, vtxtPtr (txt), &nn)) /* otherwise the second sequence would silently replace the first one */
	    messcrash ("\nDuplicate sequence name %s in the targets of class %c\n at line %d of file %s\n Please rename or remove this sequence, or declare the file with another class\n"
		       , cp + 1
		       , tc->targetClass
		       , line
		       , fileName
		       ) ;
	  if (dna) fprintf (stderr, "\t%d bases\n", arrayMax (dna)) ;
	  fprintf (stderr, ".... found target ###%s###", dictName (bbG->dict, nn)) ;
	  vtxtClear (txt) ;
	  n = 0 ;
	  continue ;
	}
      /* parse the dna */
      cp-- ;
      while (*++cp)
	{
	  unsigned char cc = dnaEncodeChar[(int)(*cp)] ;
	  if (cc || *cp == '-')  /* we must accept - which encodes as zero since it is a spacer */
	    array (dnaBuf, n++, unsigned char) = cc ;
	  else
	    messcrash ("Bad character %c line %d of target fasta file %s\n", *cp, line, fileName) ;
	}
    }
  if (nn) /* register previous dna */
    {
      Array dna ;
      int iMax = arrayMax (dnaBuf) ;
      dna = array (bbG->dnas, nn, Array) = arrayHandleCreate ((iMax + 1), unsigned char, bbG->h) ;
      arrayMax (dna) = iMax ;
      memcpy (arrp (dna, 0, unsigned char), arrp (dnaBuf, 0, unsigned char), iMax) ;
    }
  if (dna) fprintf (stderr, "\t%d bases\n", arrayMax (dnaBuf)) ;
  

  ac_free (h) ;
} /* saParseTarget */
  
/**************************************************************/
/* parse, code, sort the genome and create the index on disk
 * the human index takes around 18 GigaBytes
 */
static long int saTargetIndexCreateDo (PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  Array tArray = pp->tArray ;
  BigArray cwsN[pp->nIndex] ;
  BigArray cwsShort = 0 ;
  int nMax = arrayMax (tArray) ;
  TC *tc = 0 ;
  char tBuf[25] ;
  clock_t t1, t2 ;
  long int nn = 0 ;
  int nTc = 0 ;
  BB *bbG = &(pp->bbG) ;
  
  memset (bbG, 0, sizeof (BB)) ;
  bbG->isGenome = TRUE ;
  t1 = clock () ;
  printf ("+++ %s: Parse the target files\n", timeBufShowNow (tBuf)) ;

  if (0)
    {
      int mem = 0, mx = 0 ; /* megaBytes */
      messAllocStatus (&mem) ;
      messAllocMaxStatus (&mx) ;
      fprintf (stderr, "=== Allocated %d Mb, max %d Mb\n", mem, mx) ;
    }
  
  /* parse all targets into a single bbG->seqs array, with targetClass prefix in the sequence name */
  for (int nn = 0 ; nn < nMax ; nn++)
    {
      tc = arrayp (tArray, nn, TC) ;
      if (tc->targetClass == 'A')
	continue ; /* we need to parse the genome before the introns */
      nTc++ ;
    }

  bbG->h = ac_new_handle () ;
  bbG->length = 0 ;
  bbG->dict = dictCaseSensitiveHandleCreate (1024, bbG->h) ; /* hsa-mir-21 is the precursor of hsa-miR-21 */
  bbG->dnas = arrayHandleCreate (1024, BigArray, bbG->h) ;
  bbG->cpuStats = arrayHandleCreate (128, CpuSTAT, bbG->h) ;
	
  /* the long targets are parsed before the short targets, whatever their order in the config file */
  for (int pass = 0 ; pass < 2 ; pass++)
    {
      for (int nn = 0 ; nn < nMax ; nn++)
	{
	  tc = arrayp (tArray, nn, TC) ;
	  
	  /* we need to parse the genome before the annotations */
	  if (tc->targetClass == 'A')
	    continue ;
	  if (pass != (ISSHORTCLASS (tc->targetClass) ? 1 : 0))
	    continue ;
	  
	  int ii0 = arrayMax (bbG->dnas) ;
	  saParseTarget (pp, tc, bbG) ;
	  tc->size = 0 ;
	  for (int ii = ii0 ; ii < arrayMax (bbG->dnas) ; ii++)
	    {
	      Array dna = arr (bbG->dnas, ii, Array) ;
	      tc->size += dna ? arrayMax (dna) : 0 ;
	    }
	  if (pass)
	    pp->shortLength += tc->size ;
	  else
	    pp->longLength += tc->size ;
	}
      if (! pass)
	bbG->lastBigSeq = arrayMax (bbG->dnas) ? arrayMax (bbG->dnas) : 1 ; /* entry zero is not used */
    }
  if (pp->shortLength > SHORTTARGETMAX)
    messcrash ("\nThe cumulated length of the short targets, i.e. the lower-case classes of file -T %s, is %ld bases, this exceeds the limit of %d bases\n Please check that the genome is declared with an upper-case G\n"
	       , pp->tConfigFileName
	       , pp->shortLength
	       , SHORTTARGETMAX
	       ) ;

  if (! pp->tStep)
    { /* default step, it depends on the cumulated length of all the targets */
      long int ln = 0 ;
      for (int ii = 1 ; ii < arrayMax (bbG->dnas) ; ii++)
	{
	  Array dna = arr (bbG->dnas, ii, Array) ;
	  ln += dna ? arrayMax (dna) : 0 ;
	}
      pp->tStep = (ln < 1<<20) ? 2 : 4 ;
    }
  /* automatic properties of the target classes */
  saTargetClassInit (pp, bbG) ;

  /* parse the annotations
   * the letter case may differ between the genome and the annotations, i.e. chr1 and Chr1
   * so during this parsing we use a case insensitive list of the long targets, with the same numbers
   * unless two long targets only differ by the case
   */
  DICT *caseSensitiveDict = bbG->dict ;
  DICT *noCaseDict = dictHandleCreate (1024, h) ;
  BOOL ok = TRUE ;
  for (int ii = 1 ; ok && ii < bbG->lastBigSeq ; ii++)
    ok = dictAdd (noCaseDict, dictName (bbG->dict, ii), 0) ;
  if (ok)
    bbG->dict = noCaseDict ;
  for (int nn = 0 ; nn < nMax ; nn++)
    {
      tc = arrayp (tArray, nn, TC) ;

      if (tc->targetClass == 'A')
	{
	  if (tc->format == INTRONS)
	    saIntronParser (pp, tc) ;
	  if (tc->format == GFF)
	    saGffParser (pp, tc) ;
	}
    }
  bbG->dict = caseSensitiveDict ;

  /* export the target lengths */
  ACEOUT aoChromLengths = 0 ;

  aoChromLengths = aceOutCreate (pp->indexName, "/targetSizes.txt", FALSE, pp->h) ;
  for (int ii = 1 ; ii <= dictMax (bbG->dict) ; ii++)
    {
      const char *nam = dictName (bbG->dict, ii) ;
      if (!nam) continue ;
      if (!strchr ("GMC", nam[0])) continue ;
      Array dna = array (bbG->dnas, ii, Array) ;
      int ln = arrayMax (dna) ;
      aceOutf (aoChromLengths, "%s\t%d\n", nam+2, ln) ;
      bbG->length += ln ;
    }
  ac_free (aoChromLengths) ;

  /* create the REVERSE COMPLEMENT of the GENOME */
  int iMax = bbG->nSeqs = arrayMax (bbG->dnas) ;
  globalDnaCreate (bbG) ;
  bbG->globalDnaR = bigArrayHandleCopy (bbG->globalDna, bbG->h) ;
      
  bbG->dnasR = arrayHandleCreate (iMax, Array, bbG->h) ;
  unsigned char *cp0 = bigArrayp (bbG->globalDnaR, 0, unsigned char) ;
  for (int ii = 1 ; ii <= iMax ; ii++)
    {
      Array dnaR = arrayHandleCreate (8, unsigned char, bbG->h) ;
      long int x1 = bigArr (bbG->dnaCoords, 2*ii, long int) ;      /* offset of this DNA */
      long int x2 = bigArr (bbG->dnaCoords, 2*ii + 1, long int) ;
      free (dnaR->base) ;
      arrayLock (dnaR) ;
      dnaR->base = (char *) cp0 + x1 ;
      dnaR->max = dnaR->dim = x2 - x1 ;
      reverseComplement (dnaR)  ;             /* complement in place */
      array (bbG->dnasR, ii, Array) = dnaR ;
    }
  
  for (int nn = 0 ; nn < nMax ; nn++)
    {
      tc = arrayp (tArray, nn, TC) ;

      if (0 && ! strchr ("GMCRTEBVA", tc->targetClass))
	messcrash ("\n Unrecognized class %c in target configuration, please try sortalign --help", tc->targetClass) ;
    }
  
  t2 = clock () ;
  saCpuStatRegister ("1.Parse targets" , pp->agent, bbG->cpuStats, t1, t2, arrayMax (bbG->dnas) - 1) ;
  if (0)
    {
      int mem = 0, mx = 0 ; /* megaBytes */
      messAllocStatus (&mem) ;
      messAllocMaxStatus (&mx) ;
      fprintf (stderr, "===== Allocated %d Mb, max %d Mb\n", mem, mx) ;
    }

  t1 = clock () ;
  printf ("%s : extract the target seeds\n" , timeBufShowNow (tBuf)) ;
  if (! pp->seedLength)
    {
      long int dMax = bigArrayMax (pp->bbG.globalDna) ;
      pp->seedLength = 14 ;                          /*         bacteria */
      if (pp->knownIntrons)       pp->seedLength = 16 ; 
      if (dMax > (0x1 << 20)) pp->seedLength = 16 ;  /* > 1 Mb droso, worm, zebrafish */
      if (dMax > (0x1 << 28)) pp->seedLength = 18 ;  /* > 256 Mb , human */
    }

  int NN = pp->nIndex ;
#ifdef USE_TORCH
  /* do not edit sedlength or NN if using magic2_torch */
  pp->nIndex = NN = 16 ; pp->seedLength = 18 ;
  pp->seedLength = 18 ;
#endif


  if (pp->seedLength >= 19)
    { pp->seedLength = 19 ; NN = 64 ; }
  else if (pp->seedLength == 18 && NN < 16)
    NN = 16 ;
  else if (pp->seedLength == 17 && NN < 4)
    NN = 4 ;
  pp->nIndex = NN ;
  
  saCodeSequenceSeeds (pp, bbG, pp->tStep) ;
  if (pp->shortLength)
    { /* additional index of the short targets */
      saCodeShortSeeds (pp, bbG) ;
      cwsShort = bbG->cwsShort ;
      bbG->cwsShort = 0 ;
    }
  if (pp->knownIntrons)
    saCodeIntronSeeds (pp, bbG) ;

  for (int k = 0 ; k < NN ; k++)
    {
      long int n1 = bigArrayMax (bbG->cwsN[k]) ;
      cwsN[k] = bbG->cwsN[k] ;
      bbG->cwsN[k] = 0 ;
      nn += n1 ; 
    }
  for (int k = 0 ; k < NN ; k++)
    {
      long int n1 = bigArrayMax (cwsN[k]) ;
      if (1)
	{
	  int mem = 0, mx = 0 ; /* megaBytes */
	  messAllocStatus (&mem) ;
	  messAllocMaxStatus (&mx) ;
	  fprintf (stderr, "=== k=%d , %ld/%ld words %.1f %%,  Allocated %d Mb, max %d Mb\n", k, n1, nn, 100.0*n1/nn,  mem, mx) ;
	}
  }
  t2 = clock () ;
  saCpuStatRegister ("2.Extract target seeds" , pp->agent, bbG->cpuStats, t1, t2, bbG->nSeqs) ;
  t1 = clock () ;

  printf ("%s : sort the target seeds\n" , timeBufShowNow (tBuf)) ;
  for (int k = 0 ; k < NN ; k++)
    {
#ifdef USE_TORCHzzzz
      bbG->gpu += saSort (cwsN[k], 5) ;   /* signed seed sort for torch bucketize */
#else
      bbG->gpu += saSort (cwsN[k], 1) ;   /* unsigned cwOrder */
#endif
    }
#ifdef USE_TORCHzzzz
#else
  if (cwsShort)
    bbG->gpu += saSort (cwsShort, 1) ;   /* unsigned cwOrder */
#endif

  t2 = clock () ;
  saCpuStatRegister ("3.Sort seeds" , pp->agent, bbG->cpuStats, t1, t2, nn) ;
  if (0)
    {
      int mem = 0, mx = 0 ; /* megaBytes */
      messAllocStatus (&mem) ;
      messAllocMaxStatus (&mx) ;
      fprintf (stderr, "=== Allocated %d Mb, max %d Mb\n", mem, mx) ;
    }
  t1 = clock () ;

  printf ("%s : write the index to disk\n" , timeBufShowNow (tBuf)) ;
  bbG->cwsN = halloc ((NN+1) * sizeof(BigArray), bbG->h) ;
#ifdef USE_TORCH
  bbG->cwsU = halloc (NN * sizeof(BigArray), bbG->h) ;
  bbG->cwsP = halloc (NN * sizeof(BigArray), bbG->h) ;
#endif
  for (int kk = 0 ; kk < NN ; kk++)
    {
      bbG->cwsN[kk] = GenomeAddSkips (pp, cwsN[kk], bbG, kk) ;
      bigArrayDestroy (cwsN[kk]) ; cwsN[kk] = 0 ;
    }
  if (cwsShort)
    bbG->cwsShort = GenomeAddSkips (pp, cwsShort, bbG, -1) ;
  bigArrayDestroy (cwsShort) ;

  storeTargetIndex (pp, pp->tStep) ;
  
  t2 = clock () ;
  saCpuStatRegister ("4.Write the index to disk" , pp->agent, bbG->cpuStats, t1, t2, nn) ;
  if (1)
    {
      int mem = 0, mx = 0 ; /* megaBytes */
      messAllocStatus (&mem) ;
      messAllocMaxStatus (&mx) ;
      fprintf (stderr, "=== Allocated %d Mb, max %d Mb\n", mem, mx) ;
    }

  ac_free (h) ;
  return nn ;
} /* saTargetIndexCreateDo */

/**************************************************************/
static char *absoluteFileName (const char *fNam, AC_HANDLE h)
{
  while (fNam[0] == '.' && fNam[1] == '/') /* filName exports ./f */
    fNam += 2 ;
  return filGetFullPath ((char *)fNam, h) ;
} /* absoluteFileName */

/**************************************************************/
/* copy in the index directory the config file used to create the index
 * comments and options are preserved
 * the target file names are replaced by their absolute names
 *   so the index can be used from any directory
 * the size of each target and the bonus of its class are added in column 3
 *   so the aligner uses the bonus chosen by the index constructor
 */
static void saTargetConfigExport (PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  ACEOUT ao = aceOutCreate (hprintf (h, "%s/tConfig", pp->indexName), 0, 0, h) ;
  Array tcs = pp->tArray ;
  int nn = 0, nMax = tcs ? arrayMax (tcs) : 0 ;

  if (! pp->tConfigFileName)
    {
      if (nMax)
	{
	  TC *tc = arrp (tcs, 0, TC) ;
	  aceOutf (ao, "G\t%s\tsize=%ld,bonus=%d\n", absoluteFileName (tc->fileName, h), tc->size, tc->bonus) ;
	}
    }
  else
    { /* parse exactly as in saTargetParseConfig, the valid lines are numbered as in pp->tArray */
      ACEIN ai = aceInCreate (pp->tConfigFileName, 0, h) ;
      int nBlank = 0 ;

      while (aceInCard (ai))
	{
	  const char *line = aceInPos (ai) ;
	  char *card = strnew (line ? line : "", h) ;
	  char *cp = aceInWord (ai) ;
	  
	  if (! cp || ! *cp)
	    { nBlank++ ; continue ; }  /* drop the empty lines at the end of the file */
	  for ( ; nBlank > 0 ; nBlank--)
	    aceOut (ao, "\n") ;
	  if (*cp == '#' || nn >= nMax)
	    { aceOutf (ao, "%s\n", card) ; continue ; }
	  TC *tc = arrp (tcs, nn++, TC) ;
	  aceInStep (ai, '\t') ;
	  aceInWord (ai) ;                /* the original file name */
	  aceInStep (ai, '\t') ;
	  aceOutf (ao, "%c\t%s", tc->targetClass, absoluteFileName (tc->fileName, h)) ;
	  cp = aceInWord (ai) ;           /* the options, coma delimited, possibly followed by a comment */
	  const char *sep = "\t" ;
	  char *comment = 0 ;
	  while (cp && *cp)
	    {
	      if (*cp == '#')
		{ comment = strstr (card, cp) ; break ; }
	      char *cq = strchr (cp, ',') ;
	      if (cq) *cq++ = 0 ;
	      if (*cp && strncasecmp (cp, "bonus=", 6) && strncasecmp (cp, "size=", 5)) /* these 2 are exported below */
		{ aceOutf (ao, "%s%s", sep, cp) ; sep = "," ; }
	      cp = cq ;
	      if (! cp || ! *cp)
		{ aceInStep (ai, '\t') ; cp = aceInWord (ai) ; }
	    }
	  if (tc->targetClass != 'A')
	    aceOutf (ao, "%ssize=%ld,bonus=%d", sep, tc->size, tc->bonus) ;
	  if (comment)
	    aceOutf (ao, "\t%s", comment) ;
	  aceOut (ao, "\n") ;
	}
    }
  ac_free (h) ;
  return ;
} /* saTargetConfigExport */

/**************************************************************/
/* The human genome index consumes around 18 Gigabytes of RAM */
void saTargetIndexCreate (PP *pp)
{
  AC_HANDLE h = ac_new_handle () ;
  /* check that input files were provided */

  saConfigCleanIndexDir (pp) ;  /* only removes the files of a previous index */
  pp->tMaxTargetRepeats = pp->maxTargetRepeats ;
  saTargetIndexCreateDo (pp) ;

  if (1)
    {
      pp->wiggle_step = 1 ;
      if (pp->bbG.length >
	  10000000) pp->wiggle_step = 5 ;
      if (pp->bbG.length > 100000000) pp->wiggle_step = 10 ;
      
      /* create short utility files in the IDX index directory
       * The last 3 columns allow the aligner to verify that the index is complete, see saConfigCheckTargetIndex
       */
      ACEOUT ao = aceOutCreate (filName (pp->indexName, "/seedLength", "w") , 0, 0, h) ;
      aceOutf (ao, "%s\t%d\t%d\t%d\t%d\t%ld\t%d\t%ld\t%ld\n# Version\tSeedLength\ttStep\tmaxTargetRepeats\twiggle_step\tGenome_length\tNumber_of_indexes\tGene_segments\tKnown_introns\n"
	       , INDEXVERSION
	       , pp->seedLength
	       , pp->tStep
	       , pp->maxTargetRepeats
	       , pp->wiggle_step
	       , pp->bbG.length
	       , pp->nIndex
	       , saIndexCountGBX (pp, "/geneBoxes.sortali")
	       , saIndexCountGBX (pp, "/knownIntrons.sortali")
	       ) ;
      
      /* copy the actual config file used to create the index, with absolute file names */
      saTargetConfigExport (pp) ;
    }
  ac_free (h) ;
  return ;
}  /* saTargetIndexCreate */

/**************************************************************/
/**************************************************************/

static long int genomeParseBinary (const PP *pp, BB *bbG)
{
  AC_HANDLE h = ac_new_handle () ;
  const char *fNam = 0 ;
  DICT *dict = 0 ;
  long int ii, iMax, nn = 0 ;
  int NN = pp->nIndex ;
  
  clock_t t1, t2 ;

  t1 = clock () ;
  /* initialise the bbG (genome) block */
  bbG->h = ac_new_handle () ;
  bbG->cpuStats = arrayHandleCreate (128, CpuSTAT, bbG->h) ;
  bbG->dict = dict = dictCaseSensitiveHandleCreate (128, 0) ; // was bbG->h so it is not killed if we still export the wiggles late
  
  /* memory map the target DNA, seed Index, and Identifiers */
  BOOL READONLY = TRUE ;
  /* TRUE: memory mapping,
   * FALSE: read the data from disk into memory,
   *        100s slower in human
   */

  bbG->cwsN = halloc (NN * sizeof (BigArray), bbG->h) ;
  for (int k = 0 ; k < NN ; k++)
    {
      fNam = hprintf (h, "%s.%d", pp->tFileBinaryCwsName, k) ;
      bbG->cwsN[k] = bigArrayMapRead (fNam, CW, READONLY, 0) ; /* memory map the seed index */
      nn += bigArrayMax (bbG->cwsN[k]) ;
    }
  if (pp->tFileBinaryCwsShortName)
    bbG->cwsShort = bigArrayMapRead (pp->tFileBinaryCwsShortName, CW, READONLY, 0) ; /* memory map the seed index of the short targets */

#ifdef USE_TORCH
 if (pp->gpu)
    {
      BigArray cwsU = 0, cwsP = 0, cwsN = 0 ;
      int allOk = TRUE ;
      for (int k = 0 ; allOk && k < NN ; k++)
        {
          fNam = hprintf (h, "%s/cwsU.%d", pp->indexName, k) ;
          cwsU = bigArrayMapRead (fNam, unsigned int, READONLY, 0) ;
          fNam = hprintf (h, "%s/cwsP.%d", pp->indexName, k) ;
          cwsP = bigArrayMapRead (fNam, unsigned int, READONLY, 0) ;
          cwsN = bbG->cwsN[k] ;
          if (!cwsU || !cwsP || !cwsN) { allOk = FALSE ; break ; }
          long K = bigArrayMax (cwsU) ;
          long M = bigArrayMax (cwsN) ;
          unsigned int *vU = bigArrp (cwsU, 0, unsigned int) ;
          unsigned int *vP = bigArrp (cwsP, 0, unsigned int) ;
          unsigned int *vN = (unsigned int *) bigArrp (cwsN, 0, CW) ;

          /* upload to every initialised GPU */
          for (int g = 0 ; g < pp->nGpu ; g++)
            if (! saTorchIndexUpload (pp->torchDev[g], k, vU, K, vP, vN, M))
              { allOk = FALSE ; break ; }

          ac_free (cwsU) ;
          ac_free (cwsP) ;
        }
      bbG->gpu = allOk ;
    }
  
#endif
  
  fNam = pp->tFileBinaryDnaName ;
  bbG->globalDna = bigArrayMapRead (fNam, unsigned char, READONLY, bbG->h) ; /* memory map the DNA */

  fNam = pp->tFileBinaryDnaRName ;
  bbG->globalDnaR = bigArrayMapRead (fNam, unsigned char, READONLY, bbG->h) ; /* memory map the reversed complemented DNA */

  fNam = pp->tFileBinaryCoordsName ;
  bbG->dnaCoords = bigArrayMapRead (fNam, long int, READONLY, bbG->h) ; /* memory map the shared coordinates of the individual chromosomes in the globalDna/globalDnaR arrays */

  /* seqids is a char array, we need to transfer it to a dict */
  saDictMapRead (dict, pp->tFileBinaryIdsName) ;

  /* create ancilary target dna arrays,
   * their memory is shared with the globalDna array
   * the coordinate of the seeds refer to the globalDna array
   */
  
  bbG->length = 0 ;
  bbG->lastBigSeq = 0 ;
  iMax = dictMax (dict) ;
  bbG->nSeqs = iMax ; 
  bbG->dnas = arrayHandleCreate (iMax + 1, Array, bbG->h) ;
  bbG->dnasR = arrayHandleCreate (iMax + 1, Array, bbG->h) ;
  /* entry zero is fake, because we index via a dictionary */
  array (bbG->dnas, 0, Array) = 0 ;
  array (bbG->dnasR, 0, Array) = 0 ;
  for (ii = 1 ; ii <= iMax ; ii++)
    {
      /* coords[iMax+1] is valid and initialised to bbG->length */
      long int x1 = bigArr (bbG->dnaCoords, 2*ii, long int) ;
      long int x2 = bigArr (bbG->dnaCoords, 2*ii + 1, long int) ;
      Array dna = arrayHandleCreate (8, unsigned char, bbG->h) ;
      Array dnaR = arrayHandleCreate (8, unsigned char, bbG->h) ;

      array (bbG->dnas, ii, Array) = dna ;
      array (bbG->dnasR, ii, Array) = dnaR ;
      /* manipulate the ancilary dna arrays */
      arrayLock (dna) ; /* protect dna->base. It must not be freed */

      free (dna->base) ;
      dna->base = bigArrp(bbG->globalDna, x1, char) ; 
      dna->max = dna->dim = x2 - x1 ;
      bbG->length += dna->max ;
      const char *cp = dictName (bbG->dict, ii) ;
      if (cp && *cp == 'G') bbG->genomeLength += dna->max ;
      if (cp && ISSHORTCLASS (*cp) && ! bbG->lastBigSeq)
	bbG->lastBigSeq = ii ; /* the short targets come last, see saTargetIndexCreateDo */
      arrayLock (dnaR) ; /* protect dnaR->base */

      free (dnaR->base) ;
      dnaR->base = bigArrp(bbG->globalDnaR, x1, char) ; 
      dnaR->max = dnaR->dim = x2 - x1 ;
    }

  if (! bbG->lastBigSeq)
    bbG->lastBigSeq = iMax + 1 ;

  /*  Get thread CPU time at end */
  t2 = clock () ;
  saCpuStatRegister ("1.memMapTargets" , pp->agent, bbG->cpuStats, t1, t2, nn) ; 
  ac_free (h) ;
  return nn ; 
} /* genomeParseBinary */

/**************************************************************/

void saTargetIndexGenomeParser (const void *vp)
{
  AC_HANDLE h = ac_new_handle () ;
  const PP *pp = vp ;
  BB bbG = pp->bbG ;
  char tBuf[25] ;
  
  clock_t t2 =0,       t1 = clock () ;
  printf ("+++ %s: Start genome parser\n", timeBufShowNow (tBuf)) ;


  memset (&bbG, 0, sizeof (BB)) ;
  long int nn = genomeParseBinary (pp, &bbG) ;
  t2 = clock () ;


#ifdef USE_GPU
  int NN = pp->nIndex ;
  CW** index_parts = halloc (NN * sizeof(CW*), h) ;
  long int *sizes = halloc (NN * sizeof(long int), h) ;
  for (int i = 0 ; i < NN ; i++)
    {
      index_parts[i] = bigArrayp (bbG.cwsN[i], 0, CW);
      sizes[i] = bigArrayMax (bbG.cwsN[i]);
    }

  bbG.gpu_idx = GPUIndexCreate (index_parts, sizes, NN) ;
  for (int i = 0 ; i < NN ; i++)
    { ac_free (bbG.cwsN[i]) ; bbG.cwsN[i] = 0 ; }
  
#endif


  saCpuStatRegister ("1.GParserDone" , pp->agent, bbG.cpuStats, t1, t2, nn) ;
  channelPut (pp->gmChan, &bbG, BB) ;
  channelClose (pp->gmChan) ;
  printf ("--- %s: Stop binary genome parser\n", timeBufShowNow (tBuf)) ;

  ac_free (h) ;
  return ;
} /* genomeParser */

/**************************************************************/
/**************************************************************/
/**************************************************************/
