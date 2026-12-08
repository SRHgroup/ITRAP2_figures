# Rebuild leader sequences from V-call annotations and the dated IMGT FASTA.
# Source: scripts/Knock_in_validation.R:13-50,63-64; function body preserved
# except that its package lookup is private instead of attaching stringdist.
# The historical fallback uses avail[1] and appends '*', even though amatch
# is calculated. This behavior is preserved, not corrected.
# Diagnostic verification: all 8,141 retained cells matched for BOTH chains;
# alpha 4,477 nonmissing (760 fallback suffixes), beta 6,427 (679 suffixes).
# Tested with Biostrings 2.70.3, stringdist 0.9.15, magrittr 2.0.3.
# Input FASTA: 2023-01-20_202250-7_Homo+sapiens_ABGD_LVDJC.fasta.
# readDNAStringSet warns about 913 ignored invalid one-letter codes in that
# historical file; unique() leaves 603 records. The input is never rewritten.
# Returns only l_part_alpha/l_part_beta with the supplied metadata row names.
# Usage: AddMetaData(ones, rebuild_ones_leaders(ones@meta.data, fasta_file))

rebuild_ones_leaders <- local({
  for (pkg in c("Biostrings", "stringdist", "magrittr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Required R package: ", pkg)
  }
  `%>%` <- magrittr::`%>%`
  amatch <- stringdist::amatch
  extract_tcr_lvdjc <- function(vdj_gene, part='L-PART', imgt_fasta){
    # amatch resolves privately to stringdist::amatch.
    
    if (is.na(vdj_gene)){
      return(NA)
    } else{
      
      vdj_gene <- gsub(',.+', '', vdj_gene)
      tcr <- gsub('\\*', '\\\\\\*', vdj_gene)
      tcr_p <- paste0(tcr, '.+', part)
      
      if (sum(grepl(tcr_p, names(imgt_fasta))) == 0){
        seq <- paste0(gsub('-.+|\\/.+', '', tcr),
                      '.+', part)
        avail <- grep(seq, names(imgt_fasta), value=T) %>% 
          gsub('.+\\|T', 'T', .) %>%
          gsub('\\|Homo.+', '', .)
        
        if (length(avail) == 0){
          seq <- paste0(gsub('\\*.+|\\\\', '', tcr),
                        '.+', part)
          avail <- grep(seq, names(imgt_fasta), value=T) %>% 
            gsub('.+\\|T', 'T', .) %>%
            gsub('\\|Homo.+', '', .)
          
        }
        
        vdj_gene <- amatch(vdj_gene, avail, maxDist = 5)
        tcr <- gsub('\\*', '\\\\*', avail[1])
        tcr_p <- paste0(tcr, '.+', part)
        
        return(imgt_fasta[[grep(tcr_p, names(imgt_fasta), value = T)]] %>% as.character() %>% paste0(., '*'))
      } else{
        return(imgt_fasta[[grep(tcr_p, names(imgt_fasta), value = T)]] %>% as.character())
      }
    }
  }
  function(metadata, fasta_file) {
    stopifnot(is.data.frame(metadata),
              all(c("v_call_alpha", "v_call_beta") %in% names(metadata)),
              length(fasta_file) == 1L, file.exists(fasta_file))
    imgt <- unique(Biostrings::readDNAStringSet(fasta_file))
    result <- data.frame(row.names = rownames(metadata))
    for (chain in c("alpha", "beta")) {
      calls <- as.character(metadata[[paste0("v_call_", chain)]])
      unique_calls <- unique(calls)
      # Lookup once per unique V-call; the original function is deterministic.
      lookup <- vapply(unique_calls, function(v) {
        as.character(extract_tcr_lvdjc(v, imgt_fasta = imgt))
      }, character(1))
      result[[paste0("l_part_", chain)]] <- unname(lookup[match(calls, unique_calls)])
    }
    result
  }
})
