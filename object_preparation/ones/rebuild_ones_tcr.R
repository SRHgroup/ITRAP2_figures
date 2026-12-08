# Independently reconstruct the 1OS TCR metadata from raw chain TSVs.
# Provenance: scripts/1OS.R:14-51,119-127,542; scripts/hacked_scoper.R.
# Frozen hacked_scoper source SHA-256: 0968c4d42076bd3b69a3b32bfd10325330ca756133c004169b2f2dcb84792fa1
# The five historical functions below are private: sourcing this file does not
# define/replace identicalClones, prepare_db, or groupGenes in the caller.
# Compatibility restoration: hacked_scoper.R:168-169 says V/J grouping should
# exclude junction length (added separately at 563-569), but its current calls
# at 547/556 include it. The private groupGenes wrapper enforces junc_len=NULL.
# This independently regenerates all reference numeric IDs; no reference ID
# mapping or saved metadata is consulted. Exact numbering was validated with
# R 4.3.1, scoper 1.3.0, alakazam 1.3.0, dplyr 1.1.3; C ordering is explicit.
# Deduplication: highest UMI per cell; first input row on a tie. Independently
# validated against every retained sequence, then confirmed in the definition
# /net/domus/home/people/grinos/scripts/sc_skcm/Functions.R:92-104 (which.max).
# Preserve the original productive flags in productive_alpha_input and
# productive_beta_input. By default the historical productive_* columns mean
# chain presence, as explicitly implemented in the related local source
# /Users/grinos/Desktop/SC_SKCM/scripts/01_ProcessData.R:296-300 before metadata
# alignment (line359). This exactly reproduces the saved ones flags; direct
# 1OS execution of that related source is not established. Set
# legacy_presence_flags=FALSE to keep functional flags in productive_* too.
# input_dir is the SC_1OS folder, containing vdj-t/ and the count matrix.
# Usage: tcr <- rebuild_ones_tcr(input_dir); optional cells aligns all metadata
# to a supplied retained cell vector. Returns a data.frame; performs no writes.

rebuild_ones_tcr <- local({
  for (pkg in c("scoper", "alakazam", "dplyr", "readr", "stringi", "foreach")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Required R package: ", pkg)
  }
  historical <- new.env(parent = asNamespace("scoper"))
  evalq({
    identicalClones <- function (db, method = c("nt", "aa"), junction = "junction", 
                                 v_call = "v_call", j_call = "j_call", clone = "clone_id", 
                                 fields = NULL, cell_id = NULL, locus = "locus", only_heavy = TRUE, 
                                 split_light = TRUE, first = FALSE, cdr3 = FALSE, mod3 = FALSE, 
                                 max_n = 0, nproc = 1, verbose = FALSE, log = NULL, summarize_clones = TRUE) 
    {
      results <- defineClonesScoper(db = db, method = match.arg(method), 
                                    model = "identical", junction = junction, v_call = v_call, 
                                    j_call = j_call, clone = clone, fields = fields, cell_id = cell_id, 
                                    locus = locus, only_heavy = only_heavy, split_light = split_light, 
                                    first = first, cdr3 = cdr3, mod3 = mod3, max_n = max_n, 
                                    nproc = nproc, verbose = verbose, log = log, summarize_clones = summarize_clones)
      if (summarize_clones) {
        return_list <- new("ScoperClones", db = results$db, vjl_groups = results$vjl_gps, 
                           inter_intra = results$inter_intra, eff_threshold = results$eff_threshold)
        return(return_list)
      }
      else {
        return(results)
      }
    }
    
    defineClonesScoper <- function(db,
                                   model = c("identical", "hierarchical", "spectral"),
                                   method = c("nt", "aa", "novj", "vj"),
                                   linkage = c("single", "average", "complete"), normalize = c("len", "none"),
                                   germline = "germline_alignment", sequence = "sequence_alignment",
                                   junction = "junction", v_call = "v_call", j_call = "j_call", clone = "clone_id",
                                   fields = NULL, cell_id = NULL, locus = NULL, only_heavy = TRUE, split_light = TRUE,
                                   targeting_model = NULL, len_limit = NULL,
                                   first = FALSE, cdr3 = FALSE, mod3 = FALSE, max_n = 0, 
                                   threshold = NULL, base_sim = 0.95,
                                   iter_max = 1000, nstart = 1000, nproc = 1,
                                   verbose = FALSE, log = NULL,
                                   summarize_clones = TRUE) {
      ### get model
      model <- match.arg(model)
      
      ### get method
      method <- match.arg(method)
      
      # Initial checks
      if (!is.data.frame(db)) {
        stop("'db' must be a data frame")
      }
      
      ### check model andmethod
      if (model == "identical") {
        if (!(method %in% c("nt", "aa"))) {
          stop(paste0("'method' should be one of 'nt' or 'aa' for model '", model, "'.")) 
        }
      } else if (model == "hierarchical") {
        ### get normalize
        normalize <- match.arg(normalize)
        if (!normalize %in% c("len", "none")) { 
          stop(paste0("'normalize' should be one of 'len' or 'none for model '", model, "'.")) 
        }
        ### get linkage
        linkage <- match.arg(linkage)
        if (!linkage %in% c("single", "average", "complete")) { 
          stop(paste0("'linkage' should be one of 'single', 'average', or 'complete' for model '", model, "'.")) 
        }
        ### check threshold
        if (is.null(threshold) | threshold > 1) {
          stop(paste0("'threshold' should be a positive value less than 1 for model '", model, "'.")) 
        }
      } else if (model == "spectral") {
        if (!method %in% c("novj", "vj")) { 
          stop(paste0("'method' should be one of 'novj' or 'vj' for model '", model, "'.")) 
        }
      }  else {
        stop("model must be one of 'identical', 'hierarchical', or 'spectral'.")
      }
      
      ### temp columns
      temp_cols <- c("vj_group", "vjl_group", "junction_l",  "cdr3_col", "clone_temp", "cell_id_temp")
      
      ### check for invalid columns
      invalid_cols <- c(clone, temp_cols)
      if (any(invalid_cols %in% colnames(db))) {
        stop("Column(s) '", paste(invalid_cols[invalid_cols %in% colnames(db)], collapse = "', '"), "' already exist.",
             "\n Invalid column names are: '", paste(invalid_cols, collapse = "', '"), "'.")
      }
      
      ### summarize_clones is not active for fields grouping
      if (!is.null(fields) & summarize_clones) {
        stop("when grouping by `fields`, 'summarize_clones' should be `FALSE`.")
      }
      
      ### check general required columns
      columns <- c(junction, v_call, j_call, fields) 
      check <- checkColumns(db, columns)
      if (is.character(check)) { 
        stop(check)
      }
      
      ### check required columns for method "vj"
      if (model == "spectral" & method == "vj") {
        columns <- c(germline, sequence) 
        check <- checkColumns(db, columns)
        if (is.character(check)) { 
          stop(check)
        }
      } 
      
      ### check single-cell mode
      single_cell <- FALSE
      if (!is.null(cell_id) & !is.null(locus)) {
        # Check required columns for single-cell mode
        columns <- c(cell_id, locus) #, fields
        check <- checkColumns(db, columns)
        if (check != TRUE) { stop(check) }
        
        # make a temp cell_id column to keep cell_ids specific to each fields 
        if (!is.null(fields)) {
          db$cell_id_temp <- db %>%
            dplyr::group_by(!!!rlang::syms(fields)) %>% 
            dplyr::group_indices() 
          db$cell_id_temp <- stri_join(db[[cell_id]], db$cell_id_temp, sep="_")     
          cell_id <- "cell_id_temp"
        }
        
        # check locus column
        valid_loci <- c("IGH", "IGI", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG")
        check <- !all(unique(db[[locus]]) %in% valid_loci)
        if (check) {
          stop("The locus column contains invalid loci annotations.")
        }
        # check multiple heavy chains
        x <- sum(table(db[[cell_id]][db[[locus]] == "IGH"]) > 1)
        if (x > 0) {
          stop(paste(x, "cell(s) with multiple heavy chains found. One heavy chain per cell is expected."))
        }
        # check multiple beta chains
        x <- sum(table(db[[cell_id]][db[[locus]] == "TRB"]) > 1)
        if (x > 0) {
          stop(paste(x, "cell(s) with multiple beta chains found. One beta chain per cell is expected."))
        }
        # check multiple delta chains
        x <- sum(table(db[[cell_id]][db[[locus]] == "TRD"]) > 1)
        if (x > 0) {
          stop(paste(x, "cell(s) with multiple delta chains found. One delta chain per cell is expected."))
        }
        # if passed
        single_cell <- TRUE
      } 
      
      ### check verbose and log
      verbose <- ifelse(verbose, 1, 0)
      if (!is.null(log)) {
        out_dir <- dirname(log)
        if (!dir.exists(out_dir)) stop("out_dir '", out_dir, "' does not exist.")
        log_verbose <- 1
        log_verbose_name <- basename(log)
        cat(file=file.path(out_dir, log_verbose_name), append=FALSE)
      } else {
        log_verbose <- 0
      }
      
      ### prepare db
      ### Creates the initial vjl groups to identify clonally related sequences
      ### using the heavy chain.
      ### The vj group is created with groupGenes, using heavy chaing v and j calls only
      ### (only_heavy=T) or also considering the vj light chain call (only_heavy=F). 
      ### Then an additional l group is added, based on the junction length, not
      ### using thegroupGenes. As only the heavy chain data is used for cloning, 
      ### only the heavy chain sequences' junction length matters. At this point,
      ### single cell data has one heavy chain sequence per cell, and one cell can
      ### only belong to a v+j+heavy-chain-junction-length group.
      results_prep <- prepare_db(db = db, 
                                 junction = junction, v_call = v_call, j_call = j_call,
                                 first = first, cdr3 = cdr3, fields = fields,
                                 cell_id = cell_id, locus = locus, only_heavy = only_heavy,
                                 mod3 = mod3, max_n = max_n)
      db <- results_prep$db
      n_rmv_mod3 <- results_prep$n_rmv_mod3
      n_rmv_cdr3 <- results_prep$n_rmv_cdr3
      n_rmv_N <- results_prep$n_rmv_N
      junction_l <- results_prep$junction_l
      cdr3_col <-  results_prep$cdr3_col
      
      ### for single-cell mode: separates heavy and light chain data frames
      ### performs cloning only on heavy chains
      if (single_cell) {
        message("Running defineClonesScoper in single cell mode")
        db_l <- db[db[[locus]] %in% c("IGK", "IGL", "TRA", "TRG"), ]
        db <- db[db[[locus]] %in% c("IGH", "TRB", "TRD"), ]
      } else {
        
        ####################################################
        #message("Running defineClonesScoper in bulk mode")
        # if in bulk mode, only keep heavy chains
        message("Running defineClonesScoper in bulk mode and only keep heavy chains")
        if (!locus %in% colnames(db)) {
          message("... identifying heavy chains with getLocus(v_call).")
          db[[locus]] <- getLocus(db[[v_call]])
        }
        db <- db[db[[locus]] %in% c("IGH", "TRB", "TRD", "TRA"), ,drop=FALSE]
        ####################################################
      }
      
      if (nrow(db) == 0 ) {
        stop("Cloning requires heavy chain sequences.")
      }
      
      ### groups to use
      groupBy <- c("vjl_group", fields)
      
      ### summary of the groups
      vjl_gps <- db %>% 
        dplyr::group_by(!!!rlang::syms(groupBy)) %>%
        dplyr::summarise(group_v_call = stri_join(unique(!!rlang::sym(v_call)), collapse=","),
                         group_j_call = stri_join(unique(!!rlang::sym(j_call)), collapse=","),
                         group_junction_length = unique(!!rlang::sym(junction_l)),
                         group_size = n())
      vjl_gps$group_v_call <- sapply(1:nrow(vjl_gps), 
                                     function(i){ stri_join(unique(stri_split_fixed(vjl_gps$group_v_call[i], ",")[[1]]), collapse=",") })
      vjl_gps$group_j_call <- sapply(1:nrow(vjl_gps), 
                                     function(i){ stri_join(unique(stri_split_fixed(vjl_gps$group_j_call[i], ",")[[1]]), collapse=",") })
      n_groups <- nrow(vjl_gps)
      
      ### create cluster of nproc size and export namespaces
      if(nproc == 1) {
        # If needed to run on a single core/cpu then, register DoSEQ
        # (needed for 'foreach' in non-parallel mode)
        registerDoSEQ()
      } else if( nproc > 1 ) {
        cluster <- parallel::makeCluster(nproc, type="PSOCK")
      } else {
        stop('Nproc must be positive.')
      }
      
      ### export function to clusters
      if (nproc > 1) { 
        export_functions <- list("passToClustering_lev1", "passToClustering_lev2", "passToClustering_lev3", "passToClustering_lev4",
                                 "findGapSmooth", "infer", "krnlMtxGenerator", "makeAffinity", "laplacianMtx", 
                                 "rangeAtoB", "likelihoods", "pairwiseMutions", "pairwiseMutMatrix",
                                 "printVerbose", "logVerbose","stri_join")
        parallel::clusterExport(cluster, export_functions, envir=environment())
        registerDoParallel(cluster, cores=nproc)
      }
      
      ### perform clustering for each group
      gp <- NULL
      db_cloned <- foreach(gp=1:n_groups,
                           .final=dplyr::bind_rows,
                           .inorder=TRUE,
                           .errorhandling='stop') %dopar% { 
                             # *********************************************************************************
                             # filter each group
                             vjl_gp <- vjl_gps$vjl_group[gp]
                             gp_vcall <- vjl_gps$group_v_call[gp]
                             gp_jcall <- vjl_gps$group_j_call[gp]
                             gp_lent <- vjl_gps$group_junction_length[gp]
                             gp_size <- vjl_gps$group_size[gp]
                             db_gp <- dplyr::filter(db, !!rlang::sym("vjl_group") == vjl_gp)
                             
                             # pass the group for clustering
                             # cat(paste(vjl_gp, "here"), sep="\n")  # for tests
                             results <- passToClustering_lev1(db_gp,
                                                              model = model,
                                                              method = method,
                                                              linkage = ifelse(model == "hierarchical", linkage, NA),
                                                              normalize = ifelse(model == "hierarchical", normalize, NA),
                                                              germline = germline,
                                                              sequence = sequence,
                                                              junction = junction,
                                                              mutabs = targeting_model,
                                                              len_limit = len_limit,
                                                              cdr3 = cdr3,
                                                              cdr3_col = cdr3_col,
                                                              threshold = threshold,
                                                              base_sim = base_sim,
                                                              iter_max = iter_max, 
                                                              nstart = nstart)
                             idCluster <- results$idCluster
                             n_cluster <- results$n_cluster
                             # cat(paste(vjl_gp), sep="\n")  # for tests
                             
                             if (length(idCluster) == 0 | any(is.na(idCluster))) {
                               stop(printVerbose(n_groups, gp, model, method, linkage, cdr3,
                                                 gp_vcall, gp_jcall, gp_lent, gp_size, n_cluster) )  
                             } 
                             
                             # check verbose
                             if (verbose) { printVerbose(n_groups, gp, model, method, linkage, cdr3,
                                                         gp_vcall, gp_jcall, gp_lent, gp_size, n_cluster) 
                             }
                             
                             # check log verbose
                             if (log_verbose) { logVerbose(out_dir, log_verbose_name,
                                                           n_groups, gp, model, method, linkage, cdr3,
                                                           gp_vcall, gp_jcall, gp_lent, gp_size, n_cluster) }
                             
                             # attache clones
                             db_gp[[clone]] <- stri_join(gp, idCluster, sep="_")   
                             
                             # return result from each proc
                             return(db_gp)
                             # *********************************************************************************
                           }
      
      ### stop the cluster
      if (nproc > 1) { parallel::stopCluster(cluster) }
      
      ### sort clone ids
      db_cloned$clone_temp <- db_cloned %>%
        dplyr::group_by(!!rlang::sym(clone)) %>%
        dplyr::group_indices()
      db_cloned[[clone]] <- db_cloned$clone_temp
      db_cloned <- db_cloned[order(db_cloned[[clone]]), ]
      db_cloned[[clone]] <- as.character(db_cloned[[clone]])
      db_cloned$clone_temp <- NULL
      
      ### report removed sequences
      if (mod3) {
        if (verbose) {
          cat("      MOD3_FILTER> ", n_rmv_mod3, "invalid junction length(s) (not mod3) in the", junction, "column removed.", "\n", sep=" ")   
        }
        if (log_verbose)  { 
          cat("      MOD3_FILTER> ", n_rmv_mod3, "invalid junction length(s) (not mod3) in the", junction, "column removed.", "\n", sep=" ",
              file = file.path(out_dir, log_verbose_name), append=TRUE) 
        }
      }
      if (cdr3) {
        if (verbose) {
          cat("      CDR3_FILTER> ", n_rmv_cdr3, "invalid junction length(s) (< 7) in the", junction, "column removed.", "\n", sep=" ")   
        }
        if (log_verbose)  { 
          cat("      CDR3_FILTER> ", n_rmv_cdr3, "invalid junction length(s) (< 7) in the", junction, "column removed.", "\n", sep=" ",
              file = file.path(out_dir, log_verbose_name), append=TRUE) 
        }
      }
      if (!is.null(max_n)) {
        if (verbose) {
          cat("     MAX_N_FILTER> ", n_rmv_N, "invalid junction(s) ( # of N >", max_n, ") in the", junction, "column removed.", "\n", sep=" ")   
        }
        if (log_verbose)  { 
          cat("     MAX_N_FILTER> ", n_rmv_N, "invalid junction(s) ( # of N >", max_n, ") in the", junction, "column removed.", "\n", sep=" ",
              file = file.path(out_dir, log_verbose_name), append=TRUE) 
        }
      }
      
      ### make summary 
      if (summarize_clones) {
        ### vjl group summary
        vjl_gps <- db_cloned %>%
          dplyr::group_by(!!rlang::sym("vjl_group")) %>%
          dplyr::summarise(sequence_count = n(),
                           v_call = paste(unique(!!rlang::sym(v_call)), collapse=","),
                           j_call = paste(unique(!!rlang::sym(j_call)), collapse=","),
                           junction_length = unique(!!rlang::sym(junction_l)),
                           clone_count = length(unique(!!rlang::sym(clone))),
                           clone_id = paste(unique(!!rlang::sym(clone)), collapse = ","))
        vjl_gps$v_call <- sapply(1:nrow(vjl_gps),
                                 function(i){ stri_join(unique(stri_split_fixed(vjl_gps$v_call[i], ",")[[1]]), collapse=",") })
        vjl_gps$j_call <- sapply(1:nrow(vjl_gps),
                                 function(i){ stri_join(unique(stri_split_fixed(vjl_gps$j_call[i], ",")[[1]]), collapse=",") })
        
        ### calculate inter and intra distances
        df_inter_intra <- calculateInterVsIntra(db = db_cloned,
                                                clone = clone,
                                                vjl_gps = vjl_gps,
                                                junction = junction,
                                                cdr3 = cdr3,
                                                cdr3_col = cdr3_col,
                                                nproc = nproc,
                                                verbose = verbose)
        
        ### calculate effective threshold
        data_eff <- select(df_inter_intra, c("distance", "label"))
        data_intra <- data_eff %>% 
          dplyr::filter(!!rlang::sym("label") == "intra", !!rlang::sym("distance") > 0)
        data_inter <- data_eff %>%
          dplyr::filter(!!rlang::sym("label") == "inter", !!rlang::sym("distance") > 0)
        
        eff_threshold <- as.numeric(NA)
        if (nrow(data_intra) > 5 & nrow(data_inter) > 5) {
          a <- data_intra$distance
          b <- data_inter$distance
          xlim = c(min(c(a,b)), max(c(a,b)))
          df <- merge(
            as.data.frame(density(a, from = xlim[1], to = xlim[2])[c("x", "y")]),
            as.data.frame(density(b, from = xlim[1], to = xlim[2])[c("x", "y")]),
            by = "x", suffixes = c(".a", ".b")
          )
          df$comp <- as.numeric(df$y.a > df$y.b)
          df$cross <- c(NA, diff(df$comp))
          df <- df[which(df$cross != 0), c("x", "y.a")]
          if (nrow(df) > 0) {
            eff_th <- df$x
            eff_th <- eff_th[mean(a) - sd(a) < eff_th & eff_th < mean(b) + sd(b)]
            if (length(eff_th) > 0) {
              eff_threshold <- round(mean(eff_th), 2)
            } 
          }    
        }
      }
      
      ### remove extra columns
      if (!is.null(fields) & single_cell) { temp_cols <- temp_cols[temp_cols != cell_id]}
      db_cloned <- db_cloned[, !(names(db_cloned) %in% temp_cols)]
      
      ### single cell pipeline
      if (single_cell) {
        db_l <- db_l[, !(names(db_l) %in% temp_cols)]
        db_l[[clone]] <- NA
        
        # If there is light chain info
        if (nrow(db_l) < 1) {
          warning("Single cell mode requested, but `db` doesn't contain light chain data. Skipping.")
        } else {
          # copy clone ids from heavy chains into light chains
          cell_ids_h <- unique(db_cloned[[cell_id]])
          cell_ids_l <- unique(db_l[[cell_id]])
          for (cellid in cell_ids_l) {
            if (cellid %in% cell_ids_h) {
              db_l[[clone]][db_l[[cell_id]] == cellid] <- db_cloned[[clone]][db_cloned[[cell_id]] == cellid]
            } 
          }
          # bind heavy and light chain data.frames
          stopifnot(all(names(db_cloned) == names(db_l)))
          db_cloned <- bind_rows(db_cloned, db_l)
          # split clones by light chains
          if (split_light) {
            clones <- unique(db_cloned[[clone]])
            clones <- clones[!is.na(clones)]
            for (cloneid in clones) {
              db_c <- dplyr::filter(db_cloned, !!rlang::sym(clone) == cloneid)
              if (length(unique(db_c[[cell_id]])) == 1) next()
              db_c[['junction_l']] <- stri_length(db_c[[junction]])
              # Create temporary fake v_call and j_call, to avoid grouping 
              # again using heavy chain gene calls. This matters if first=FALSE
              # and "linker" ambiguous calls were left out of the same cluster id
              # because of the distance threshold. The goal now is to divide the 
              # heavy chain clones using light chain info only.
              # TODO: this is probably inefficient. Test is groupGenes could handle
              # v_call=NULL and j_call=NULL. Or maybe add an option only_light.
              db_c[[v_call]][db_c[['locus']] %in% c("IGH", "TRB", "TRD")] <- "IGHV0"
              db_c[[j_call]][db_c[['locus']] %in% c("IGH", "TRB", "TRD")] <- "IGHJ0"
              db_c <- groupGenes(data = db_c,
                                 v_call = v_call,
                                 j_call = j_call,
                                 junc_len = 'junction_length', 
                                 cell_id = cell_id,
                                 locus = locus,
                                 only_heavy = FALSE,
                                 first = FALSE)
              if (length(unique(db_c$vj_group)) == 1) next()
              db_c[[clone]] <- paste(db_c[[clone]], db_c$vj_group, sep="_")
              for (cellid in unique(db_c[[cell_id]])) {
                db_cloned[[clone]][db_cloned[[clone]] == cloneid & db_cloned[[cell_id]] == cellid] <- 
                  db_c[[clone]][db_c[[cell_id]] == cellid]
              }
            }
          }  
          
          # sort clone ids
          na.count <- sum(is.na(db_cloned[[clone]]))
          if (na.count > 0) {
            db_na <- db_cloned[is.na(db_cloned[[clone]]), ]
            db_cloned <- db_cloned[!is.na(db_cloned[[clone]]), ]        
          }
          db_cloned$clone_temp <- db_cloned %>%
            dplyr::group_by(!!rlang::sym(clone)) %>%
            dplyr::group_indices()
          db_cloned[[clone]] <- db_cloned$clone_temp
          db_cloned <- db_cloned[order(db_cloned[[clone]]), ]
          db_cloned[[clone]] <- as.character(db_cloned[[clone]])
          db_cloned$clone_temp <- NULL
          if (na.count > 0) {
            db_cloned <- bind_rows(db_cloned, db_na)
          }
        }
        
      }
      if (!is.null(fields) & single_cell) { db_cloned[[cell_id]] <- NULL}
      
      # return results
      if (summarize_clones) {
        return_list <- list("db" = db_cloned,
                            "vjl_gps" = vjl_gps,
                            "inter_intra" = df_inter_intra,
                            "eff_threshold" = eff_threshold)  
        
        return(return_list)
      } else {
        return(db_cloned)
      }
    }
    
    
    prepare_db <- function(db, 
                           junction = "junction", v_call = "v_call", j_call = "j_call",
                           first = FALSE, cdr3 = FALSE, fields = NULL,
                           cell_id = NULL, locus = NULL, only_heavy = TRUE,
                           mod3 = FALSE, max_n = 0) {
      # add junction length column
      db$junction_l <- stri_length(db[[junction]])
      junction_l <- "junction_l"
      
      ### check for mod3
      # filter mod 3 junction lengths
      if (mod3) {
        n_rmv_mod3 <- sum(db[[junction_l]]%%3 != 0)
        db <- db %>% 
          dplyr::filter(!!rlang::sym(junction_l)%%3 == 0)
      } else {
        n_rmv_mod3 <- 0
      }
      
      ### check for cdr3
      # filter junctions with length > 6
      if (cdr3) {
        n_rmv_cdr3 <- sum(db[[junction_l]] <= 6)
        db <- db %>% 
          dplyr::filter(!!rlang::sym(junction_l) > 6)
        # add cdr3 column
        db$cdr3_col <- substr(db[[junction]], 4, db[[junction_l]]-3)
        cdr3_col <- "cdr3_col"
      } else {
        n_rmv_cdr3 <- 0
        cdr3_col <- NA
      }
      
      ### check for degenerate characters (non-ATCG's)
      # Count the number of non-ATCG's in junction
      if (!is.null(max_n)) {
        n_rmv_N <- sum(stri_count(db[[junction]], regex = "[^ATCG]") > max_n)
        db <- db %>% 
          dplyr::filter(stri_count(!!rlang::sym(junction), regex = "[^ATCG]") <= max_n)
      } else {
        n_rmv_N <- 0
      }
      
      ### Parse V and J columns to get gene
      if (!is.null(fields)) {
        . <- NULL
        db <- db %>%
          dplyr::group_by(!!!rlang::syms(fields)) %>%
          do(groupGenes(., 
                        v_call = v_call,
                        j_call = j_call,
                        junc_len = 'junction_length',
                        cell_id = cell_id,
                        locus = locus,
                        only_heavy = only_heavy,
                        first = first))        
      } else {
        db <- groupGenes(db,
                         v_call = v_call,
                         j_call = j_call,
                         junc_len = 'junction_length',
                         cell_id = cell_id,
                         locus = locus,
                         only_heavy = only_heavy,
                         first = first)        
      }
      
      ### groups to use
      groupBy <- c("vj_group", junction_l, fields)
      
      ### assign group ids to db
      db$vjl_group <- db %>%
        dplyr::group_by(!!!rlang::syms(groupBy)) %>%
        dplyr::group_indices()
      
      ### retrun results
      return_list <- list("db" = db, 
                          "n_rmv_mod3" = n_rmv_mod3, 
                          "n_rmv_cdr3" = n_rmv_cdr3,
                          "n_rmv_N" = n_rmv_N,
                          "junction_l" = junction_l,
                          "cdr3_col" =  cdr3_col)
      return(return_list)
    }
    
    passToClustering_lev1 <- function (db_gp, 
                                       model = c("identical", "hierarchical", "spectral"),
                                       method = c("nt", "aa", "novj", "vj"),
                                       linkage = c("single", "average", "complete"),
                                       normalize = c("len", "none"),
                                       germline = "germline_alignment",
                                       sequence = "sequence_alignment",
                                       junction = "junction",
                                       mutabs = NULL,
                                       len_limit = NULL,
                                       cdr3 = FALSE,
                                       cdr3_col = NA,
                                       threshold = NULL,
                                       base_sim = 0.95,
                                       iter_max = 1000, 
                                       nstart = 1000) {
      ### get model
      model <- match.arg(model)
      
      ### begin clustering
      if (model == "identical") {
        clone_results <- identicalClones_helper(db_gp,
                                                method = method,
                                                junction = junction,
                                                cdr3 = cdr3,
                                                cdr3_col = cdr3_col)
      } else if (model == "hierarchical") {
        clone_results <- hierarchicalClones_helper(db_gp,
                                                   method = method,
                                                   linkage = linkage,
                                                   normalize = normalize,
                                                   junction = junction,
                                                   cdr3 = cdr3,
                                                   cdr3_col = cdr3_col,
                                                   threshold = threshold)
      } else if (model == "spectral") {
        clone_results <- spectralClones_helper(db_gp,
                                               method = method,
                                               germline = germline,
                                               sequence = sequence,
                                               junction = junction,
                                               mutabs = mutabs,
                                               len_limit = len_limit,
                                               cdr3 = cdr3,
                                               cdr3_col = cdr3_col,
                                               threshold = threshold,
                                               base_sim = base_sim,
                                               iter_max = iter_max, 
                                               nstart = nstart)
      }
      
      ### retrun results
      return_list <- list("idCluster" = clone_results$idCluster, 
                          "n_cluster" = clone_results$n_cluster, 
                          "eigen_vals" = clone_results$eigen_vals)
      return(return_list)
    }
    
    identicalClones_helper <- function(db_gp,
                                       method = c("nt", "aa"),
                                       junction = "junction",
                                       cdr3 = FALSE,
                                       cdr3_col = NA) {
      ### get method
      method <- match.arg(method)
      
      ### number of sequences
      n <- nrow(db_gp)
      
      ### cloning
      seq_col <- ifelse(cdr3, cdr3_col, junction)
      if (method == "aa") {
        db_gp[[seq_col]] <- translateDNA(db_gp[[seq_col]])
      }
      idCluster <- db_gp %>% 
        dplyr::group_by(!!rlang::sym(seq_col)) %>% 
        group_indices()
      n_cluster <- length(unique(idCluster))
      eigen_vals <- rep(0, n)
      
      ### retrun results
      return_list <- list("idCluster" = idCluster, 
                          "n_cluster" = n_cluster, 
                          "eigen_vals" = eigen_vals)
      return(return_list)
    }
    # *****************************************************************************
    
    # *****************************************************************************
    
  }, envir = historical)
  base_groupGenes <- get("groupGenes", envir = historical)
  historical$groupGenes <- function(data, v_call = "v_call", j_call = "j_call",
                                    junc_len = NULL, cell_id = NULL,
                                    locus = "locus", only_heavy = TRUE,
                                    first = FALSE) {
    base_groupGenes(data, v_call = v_call, j_call = j_call, junc_len = NULL,
                    cell_id = cell_id, locus = locus, only_heavy = only_heavy,
                    first = first)
  }
  function(input_dir, cells = NULL, legacy_presence_flags = TRUE) {
    stopifnot(is.logical(legacy_presence_flags),
              length(legacy_presence_flags) == 1L, !is.na(legacy_presence_flags))
    old_options <- options(dplyr.legacy_locale = FALSE,
                           dplyr.summarise.inform = FALSE)
    on.exit(options(old_options), add = TRUE)
    cols <- c("sequence", "rev_comp", "productive", "v_call", "d_call", "j_call",
              "sequence_alignment", "germline_alignment", "junction",
              "junction_aa", "junction_length", "fwr1", "fwr2", "fwr3", "fwr4",
              "cdr1", "cdr2", "cdr3", "c_call", "consensus_count", "umi_count")
    chain_file <- c(alpha = "alpha_parse-select.tsv",
                    beta = "beta_clones_igblast-pass.tsv")
    chain_types <- readr::cols(.default = readr::col_character(),
                               rev_comp = readr::col_logical(),
                               productive = readr::col_logical(),
                               junction_length = readr::col_double(),
                               consensus_count = readr::col_double(),
                               umi_count = readr::col_double())
    parse_log <- list()
    cloned <- lapply(names(chain_file), function(chain) {
      raw <- readr::read_tsv(file.path(input_dir, "vdj-t",
                                      chain_file[[chain]]),
                             col_types = chain_types, progress = FALSE)
      parse_log[[chain]] <<- as.data.frame(readr::problems(raw))
      required <- c("cell_id", "locus", cols)
      if (length(setdiff(required, names(raw)))) stop("Missing columns in ", chain)
      # The existing alpha TSV has one malformed physical line (3461): 32,768
      # embedded NUL bytes. readr warns and parses an invalid junction F with
      # missing UMI; the historical max_n=0 filter below removes this record.
      # Preserve that parser/filter behavior and expose all parsing diagnostics.
      valid_junction <- !is.na(raw$junction) & grepl("^[ATCG]+$", raw$junction)
      if (anyNA(raw$cell_id) || any(is.na(raw$umi_count) & valid_junction)) {
        stop("Missing cell_id/umi_count for a clonable record in ", chain)
      }
      selected <- dplyr::ungroup(dplyr::slice_max(
        dplyr::group_by(raw, cell_id), umi_count, n = 1, with_ties = FALSE))
      clone_col <- paste0("clone_id_", chain)
      out <- historical$identicalClones(as.data.frame(selected), first = TRUE,
                                        summarize_clones = FALSE,
                                        clone = clone_col, junction = "junction")
      out <- out[, c("cell_id", cols, clone_col), drop = FALSE]
      names(out)[match(cols, names(out))] <- paste0(cols, "_", chain)
      out
    })
    names(cloned) <- names(chain_file)
    # Follow the original beta-anchored left join: alpha-only cells do not get
    # TCR metadata, and a missing alpha clone ID becomes the literal suffix NA.
    out <- dplyr::left_join(cloned$beta, cloned$alpha, by = "cell_id")
    out$clone_id <- paste(out$clone_id_beta, out$clone_id_alpha, sep = "_")
    out <- as.data.frame(out[, c("cell_id", "clone_id", paste0(cols, "_alpha"),
                                "clone_id_alpha", paste0(cols, "_beta"),
                                "clone_id_beta"), drop = FALSE])
    out$cell_id <- paste0("1OS_", gsub("-1", "", out$cell_id, fixed = TRUE))
    stopifnot(!anyDuplicated(out$cell_id))
    out$productive_alpha_input <- out$productive_alpha
    out$productive_beta_input <- out$productive_beta
    if (legacy_presence_flags) {
      # Match related SC_SKCM/01_ProcessData.R:296-300: perform this on the
      # beta-anchored TCR table BEFORE alignment/AddMetaData. Therefore missing
      # alpha in a beta cell is FALSE, while cells outside the TCR table remain
      # NA after alignment. These flags mean chain presence, not productivity.
      out$productive_alpha <- !is.na(out$clone_id_alpha)
      out$productive_beta <- !is.na(out$clone_id_beta)
    }
    out$productive_both <- out$productive_alpha & out$productive_beta
    if (!is.null(cells)) {
      stopifnot(is.character(cells), !anyNA(cells), !anyDuplicated(cells))
      out <- out[match(cells, out$cell_id), , drop = FALSE]
      out$cell_id <- cells
    }
    rownames(out) <- out$cell_id
    # Explicit saved-object compatibility: all 6,427 nonmissing reference
    # full_tcr strings use AA beta_alpha, whereas 1OS.R:542 currently uses NT.
    # The saved object also uses NA without clone_id, not literal NA_NA. These
    # two historical transformations have no located script line; this formula
    # is independently evaluated from raw annotations, not reference strings.
    out$full_tcr <- paste(out$junction_aa_beta, out$junction_aa_alpha, sep = "_")
    out$full_tcr[is.na(out$clone_id)] <- NA_character_
    attr(out, "input_parsing_problems") <- parse_log
    out
  }
})
