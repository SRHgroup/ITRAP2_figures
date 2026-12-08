# Reconstruct the deterministic assignment state in 1OS_dataset/ones.Rds.
# This helper reads no reference RDS and sources no exploratory scripts.
# Input: a rebuilt Seurat object with pMHC counts/data/scale.data, clone_id,
# clone_size, misc$pmhc (Barcode/pmhc), and independently rebuilt noise_score.
#
# Provenance verified 2026-11-19 on R 4.3.1:
# * Mean scale.data per clone exactly reproduces all 3,540 assignment strings.
# * Rosner alpha=.001, k=10, remove_topx/remove_for_params=2; normal-tail
#   p-values rounded to FIVE digits before within-clone BH reproduce all values.
# * Confidence uses unrounded assignment delta and smoothed-cell concordance,
#   as in scripts/background_job.R:857-867,918-925 (also background_job2.R).
# * Published script calls in 1OS.R:227-230 document normal/remove2/small=TRUE,
#   but their current median helper does not reproduce the saved large clones.
#   Mean aggregation here is an empirically verified reconstruction, not a
#   claim to have recovered the historical executable package version.
# * Stored scaled UMIs/deltas are a later update: mean(data) and normalized
#   mean(scale.data), matching ITRAP2/R/auxiliary.R:332-438 exactly.
# * Permutations allow empirical zero p-values (no 1/n floor), combine mean
#   and stability via Fisher df=4, and round to 3 digits. Default "global"
#   matches scripts/background_job.R:510: observed stability over ALL CELLS
#   is compared with stability in sampled CLONE-SIZED groups. This historical
#   formula is supported by a 15-clone matched-seed audit of saved p-values.
#   Option "clone" instead uses clone-specific observed stability, as in the
#   installed ITRAP2 0.1.0 function. Both use the clone-specific observed mean.
#   Exact historical execution/RNG state remains unproven. A fresh, recorded
#   seed makes the selected calculation reproducible, not an exact RNG replay.
# No files or installed packages are modified by this helper.

.ones_normalize <- function(x) (x - min(x)) / (max(x) - min(x))

.ones_concordance <- function(x, exclude_top_pmhc=TRUE, z_score_c=1,
                              fraction_c=.5) {
  calc <- function(m) {
    max_vals <- apply(m,2,max,na.rm=TRUE)
    apply(m,1,function(row)sum(row==max_vals,na.rm=TRUE))/ncol(m)
  }
  ans <- calc(x)
  if(exclude_top_pmhc) {
    npos <- sort(apply(x>z_score_c,1,function(v)sum(v)/length(v)),decreasing=TRUE)
    reactions <- names(npos[npos>fraction_c])
    top <- names(ans)[which.max(ans)]
    if(length(reactions)>1L) {
      if(!top %in% reactions)reactions<-c(top,reactions)
      if(reactions[1]!=top)reactions<-c(top,reactions[-which(reactions==top)])
      for(i in 2:length(reactions)) {
        remaining<-x[-match(reactions[1:(i-1)],rownames(x)),,drop=FALSE]
        adjusted<-calc(remaining)
        ans[match(reactions[i],rownames(x))]<-adjusted[match(reactions[i],rownames(remaining))]
      }
    }
  }
  ans
}

.ones_rosner <- function(scores, k=10L, alpha=.001, remove_for_params=2L) {
  # Matches the historical remove_topx implementation: remove_for_params=2
  # excludes ONE largest score when fitting the background, not two.
  n<-length(scores)
  stopifnot(n>=k+2L,all(is.finite(scores)))
  bg<-if(n<=remove_for_params+1L)scores else scores[seq_len(n-(remove_for_params-1L))]
  values<-scores[order(scores,decreasing=TRUE)[seq_len(k)]]
  r<-abs(values-mean(bg))/stats::sd(bg)
  l<-seq_len(k)-1L
  tcrit<-stats::qt(1-(alpha/2)/(n-l),df=n-l-2)
  lambda<-tcrit*(n-l-1)/sqrt((n-l-2+tcrit^2)*(n-l))
  outlier<-r>lambda;outlier[is.na(outlier)]<-FALSE
  if(any(outlier))outlier[seq_len(max(which(outlier)))]<-TRUE
  list(values=values,outlier=outlier,p=stats::pnorm(r/lambda,lower.tail=FALSE))
}

.ones_permutation <- function(pmhc_mat, barcodes_to_test, clone_coords,
                              n_permutations=1000L, stab_z=1, df=4,
                              permutation_stability=c("global","clone")) {
  permutation_stability<-match.arg(permutation_stability)
  cl_size<-length(clone_coords)
  sub_obs<-pmhc_mat[,clone_coords,drop=FALSE]
  observed_means<-setNames(rowMeans(sub_obs),rownames(sub_obs))[barcodes_to_test]
  stability_mat<-if(permutation_stability=="global")pmhc_mat else sub_obs
  observed_stabs<-setNames(rowMeans(stability_mat>stab_z),rownames(stability_mat))[barcodes_to_test]
  simulated_means<-matrix(NA_real_,nrow=nrow(pmhc_mat),ncol=n_permutations,
                          dimnames=list(rownames(pmhc_mat),NULL))
  simulated_stabs<-simulated_means
  for(i in seq_len(n_permutations)) {
    sampled_columns<-sample(ncol(pmhc_mat),cl_size,replace=FALSE)
    sub_sim<-pmhc_mat[,sampled_columns,drop=FALSE]
    simulated_means[,i]<-rowMeans(sub_sim,na.rm=TRUE)
    simulated_stabs[,i]<-rowMeans(sub_sim>stab_z,na.rm=TRUE)
  }
  pmean<-vapply(barcodes_to_test,function(p)mean(simulated_means[p,]>=observed_means[p],na.rm=TRUE),numeric(1))
  pstab<-vapply(barcodes_to_test,function(p)mean(simulated_stabs[p,]>=observed_stabs[p],na.rm=TRUE),numeric(1))
  combined<-mapply(function(p1,p2)stats::pchisq(-2*(log(p1)+log(p2)),df=df,lower.tail=FALSE),pmean,pstab)
  round(stats::p.adjust(combined,method="none"),3)
}

rebuild_ones_assignments <- function(object, skip_permutation=FALSE,
                                    n_permutations=1000L, seed=100L,
                                    permutation_stability=c("global","clone"),
                                    progress=TRUE) {
  permutation_stability<-match.arg(permutation_stability)
  stopifnot(inherits(object,"Seurat"),is.logical(skip_permutation),length(skip_permutation)==1L,
            is.finite(n_permutations),n_permutations>=1,n_permutations==as.integer(n_permutations))
  md<-object@meta.data
  stopifnot(all(c("clone_id","clone_size")%in%names(md)),
            all(c("Barcode","pmhc")%in%names(object@misc$pmhc)),
            "entropy"%in%names(object@misc$noise_score))
  smooth<-as.matrix(SeuratObject::GetAssayData(object,assay="pMHC",layer="scale.data"))
  scaled<-as.matrix(SeuratObject::GetAssayData(object,assay="pMHC",layer="data"))
  stopifnot(identical(dimnames(smooth),dimnames(scaled)),
            identical(colnames(smooth),rownames(md)),all(is.finite(smooth)),all(is.finite(scaled)))
  annotation<-object@misc$pmhc
  stopifnot(!anyDuplicated(annotation$Barcode),!anyDuplicated(annotation$pmhc),
            all(rownames(smooth)%in%annotation$Barcode),
            all(rownames(smooth)%in%rownames(object@misc$noise_score)))
  bc_to_pmhc<-setNames(annotation$pmhc,annotation$Barcode)
  entropy<-setNames(object@misc$noise_score$entropy,rownames(object@misc$noise_score))
  stopifnot(all(is.finite(entropy[rownames(smooth)])))
  high_entropy<-names(entropy)[entropy>1]
  ids<-unique(as.character(md$clone_id[!is.na(md$clone_id)]))
  coords<-split(seq_len(nrow(md)),as.character(md$clone_id))
  sizes<-vapply(ids,function(cl){
    v<-unique(md$clone_size[coords[[cl]]])
    stopifnot(length(v)==1L,!is.na(v),v==length(coords[[cl]]))
    as.integer(v)
  },integer(1))
  # Historical traversal: large clones first, then small clones; cell appearance
  # order within each group. This also defines the new permutation RNG sequence.
  ids<-c(ids[sizes>=3L],ids[sizes<3L])
  if(!skip_permutation)set.seed(seed)
  rows<-vector("list",length(ids))
  for(i in seq_along(ids)) {
    cl<-ids[i];idx<-coords[[cl]];cl_size<-length(idx)
    mean_smooth<-rowMeans(smooth[,idx,drop=FALSE])
    scores<-mean_smooth
    if(cl_size<3L)scores[high_entropy]<- -10
    scores<-sort(scores);scores[scores<0]<-0
    interpolated<-.ones_normalize(scores)
    if(sum(scores!=0)<25L && length(scores)>25L) {
      scores<-scores[order(scores)[(length(scores)-26L):length(scores)]]
    }else if(length(scores)>25L)scores<-scores[scores!=0]
    fit<-.ones_rosner(scores)
    if(!any(fit$outlier)) {
      rows[[i]]<-data.frame(clone_id=cl,pMHC_classification="Negative",pMHC_confidence="Negative",
                            pMHC_pvalues="Negative",pMHC_wclone_pvalues="NA",
                            pMHC_scaled_umis="Negative",pMHC_deltas="Negative")
      next
    }
    outliers<-scores[scores>=min(fit$values[fit$outlier])]
    feats<-names(outliers)
    stopifnot(length(feats)==sum(fit$outlier))
    within<-stats::p.adjust(round(rev(fit$p[fit$outlier]),5),method="BH")
    assignment_delta<-interpolated[feats]-mean(interpolated[!names(interpolated)%in%feats])
    concordance<-.ones_concordance(smooth[,idx,drop=FALSE])[feats]
    safe<-function(x){x[is.na(x)]<-0;pmax(x,0)}
    confidence<-round(safe(concordance)+log(cl_size)+safe(assignment_delta)-safe(entropy[feats]),2)
    permutation<-if(skip_permutation)rep(NA_real_,length(feats)) else
      .ones_permutation(scaled[feats,,drop=FALSE],feats,idx,n_permutations=n_permutations,
                        permutation_stability=permutation_stability)

    # Verified later metadata update; this deliberately differs from the
    # masked assignment delta used inside historical confidence above.
    scaled_umis<-rowMeans(scaled[,idx,drop=FALSE])[feats]
    v<-mean_smooth;v[!is.finite(v)]<-0;v<-pmax(v,0)
    norm_all<-.ones_normalize(v);names(norm_all)<-names(v)
    others<-setdiff(names(norm_all),feats)
    bg_mean<-if(length(others))mean(norm_all[others],na.rm=TRUE)else 0
    updated_delta<-norm_all[feats]-bg_mean
    updated_delta[!is.finite(updated_delta)]<-0
    rows[[i]]<-data.frame(clone_id=cl,
                          pMHC_classification=paste(unname(bc_to_pmhc[feats]),collapse=":"),
                          pMHC_confidence=paste(confidence,collapse=":"),
                          pMHC_pvalues=paste(permutation,collapse=":"),
                          pMHC_wclone_pvalues=paste(within,collapse=":"),
                          pMHC_scaled_umis=paste(round(scaled_umis,3),collapse=":"),
                          pMHC_deltas=paste(round(updated_delta,3),collapse=":"))
    if(progress && i%%100L==0L)message("Assignments: ",i,"/",length(ids))
  }
  result<-do.call(rbind,rows)
  for(field in setdiff(names(result),"clone_id"))
    object@meta.data[[field]]<-result[[field]][match(as.character(md$clone_id),result$clone_id)]
  object@misc$ones_assignment_rebuild<-list(
    aggregation="mean",assignment_layer="scale.data",rosner_alpha=.001,kmax=10L,
    params="remove_topx",remove_for_params=2L,rosner_pval_dist="normal",
    within_clone_rounding_digits=5L,within_clone_adjustment="BH",assign_small_clones=TRUE,
    cl_size_thresh=3L,entropy_thresh=1,confidence_concordance_layer="scale.data",
    permutation_computed=!skip_permutation,n_permutations=if(skip_permutation)NA_integer_ else n_permutations,
    permutation_seed=if(skip_permutation)NA_integer_ else seed,
    permutation_stability=permutation_stability,
    permutation_method=if(permutation_stability=="global")
      "Historical background_job.R:510: all-cell observed stability versus clone-sized sampled null; Fisher df4; empirical zeros; round3" else
      "Installed ITRAP2 0.1.0: clone-specific observed stability; Fisher df4; empirical zeros; round3",
    historical_permutation_method_resolved=FALSE,
    historical_permutation_method_supported="global",
    historical_permutation_method_note="A 15-clone/19-pair matched-seed diagnostic favored global stability (mean absolute error .00374 vs .02289); exact original execution and RNG remain unproven",
    historical_rng_replay=FALSE,
    metric_update="mean(data) UMIs; normalized mean(scale.data) deltas",
    code_provenance="Reconstruction verified against stored ones.Rds deterministic fields, 2026-11-19")
  object
}
