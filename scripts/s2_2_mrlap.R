# flt <-> ses MRlap sensitivity analysis; Rscript s2_2_mrlap.R
# Official API: https://github.com/n-mounier/MRlap
# Install once: install.packages('remotes'); remotes::install_github('n-mounier/MRlap')
# Full summary statistics are required, NOT the clumped UVMR instrument files.
# Effects are SD outcome / SD exposure. p_difference tests the entire MRlap
# correction (overlap + winner's curse + weak instruments), not overlap alone.


win <- Sys.info()[['sysname']] == 'Windows'
dir0 <- if (win) 'D:' else '/mnt/d' # "D:/用户/sph-xwy" else "/mnt/d/用户/sph-xwy"
outdir <- file.path(dir0, 'projects/flt_ses/analysis/02mrlap')
data_dirs <- c(flt=file.path(dir0,'data/gwas/flt/common'), ses=file.path(dir0,'data/gwas/ses/common'))
trait1 <- 'flt' # Group, group/ID, or vector of IDs
trait2 <- 'ses/ea'
direction <- 'both' # forward, reverse, both
study_total_n <- c(
  "ses/edu_age" = 307897,
  "ses/edu_degree" = 470941,
  "ses/occupation" = 279644,
  "ses/income" = 497413,
  "ses/tdi" = 462464,
  "ses/ea" = 766345,
  "ses/cp" = 257828,
  "ses/cog" = 257700,
  "ses/noncog" = 510795
)
# Cog/NonCog totals are user-supplied approximations, NOT validated effective N.
# Derived GWAS-by-subtraction traits may not satisfy the same model assumptions.
# Their results are exploratory; verify N and architecture before final inference.
ld_dir <- file.path(dir0,'data/ldref/ldsc/hm3')
hm3 <- file.path(ld_dir,'w_hm3.snplist')
plink <- Sys.getenv('PLINK_BIN',file.path(dir0,if(win) 'software/windows/plink/plink.exe' else 'software/linux/plink/plink'))
ld_prefix <- Sys.getenv('MR_LD_PREFIX',file.path(dir0,'data/ldref/opengwas/1kg.v3/EUR'))
p_cut <- 5e-8
clump_kb <- 10000
clump_r2 <- 0.001
mr_reverse <- NULL # Disable outcome-based IV removal, closer to s2_1_uvmr.R.
seed <- 12345L
# No extra F filter: MRlap applies its own instrument-selection/correction model.
# A/T and C/G SNPs excluded conservatively because Cog/NonCog lack EAF.
# LD clumping uses rsID and the local reference, not GRCh38 positions vs a GRCh37 panel.

select_traits <- function(selection, registry) {
  keys <- unique(unlist(lapply(selection,function(s) {
    hit <- if(s %in% names(data_dirs)) registry[group==s] else if(grepl('/',s,fixed=TRUE)) registry[key==s] else registry[id==s]
    if(!nrow(hit)) stop('No input: ',s)
    if(!s %in% names(data_dirs) && nrow(hit)>1) stop('Ambiguous ID: ',s)
    hit$key
  })))
  registry[match(keys,key)]
}
clean_input <- function(d,key) {
  required <- c('SNP','CHR','POS','EA','NEA','BETA','SE')
  if(!all(required %in% names(d))) stop('Missing fields: ',key)
  if(!'N' %in% names(d)) d[,N:=NA_real_]
  for(v in c('CHR','POS','BETA','SE','N')) set(d,j=v,value=suppressWarnings(as.numeric(d[[v]])))
  d[,`:=`(SNP=trimws(as.character(SNP)),EA=toupper(trimws(EA)),NEA=toupper(trimws(NEA)))]
  n_input <- nrow(d); n_missing <- sum(is.na(d$N)); total <- unname(study_total_n[key]); filled <- 0L
  if(is.finite(total)) {filled <- n_missing; d[is.na(N),N:=total]}
  d <- d[grepl('^rs[0-9]+$',SNP) & CHR %in% 1:22 & is.finite(POS) & POS>0 & POS==floor(POS) &
    EA %in% c('A','C','G','T') & NEA %in% c('A','C','G','T') & EA!=NEA &
    is.finite(BETA) & is.finite(SE) & SE>0 & is.finite(N) & N>2]
  d <- d[!paste0(EA,NEA) %in% c('AT','TA','CG','GC')]
  d <- d[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
  d[,Z:=BETA/SE]; d <- d[is.finite(Z)]
  if(!nrow(d)) stop('No valid SNPs/N: ',key)
  audit <- data.table(trait_key=key,input_rows=n_input,output_rows=nrow(d),N_filled=filled,
    study_total_N=total,N_min=min(d$N),N_median=median(d$N),N_max=max(d$N),
    exploratory=key %in% c('ses/cog','ses/noncog'))
  list(data=d[,.(SNP,CHR,POS,A1=EA,A2=NEA,Z,N)],audit=audit)
}
scalar <- function(x,n) {v<-x[[n]]; if(is.numeric(v) && length(v)==1) as.numeric(v) else NA_real_}
summarize_fit <- function(fit) {
  ans <- list()
  for(section in c('MRcorrection','LDSC','GeneticArchitecture'))
    for(n in names(fit[[section]])) if(n!='IVs' && is.numeric(fit[[section]][[n]]) && length(fit[[section]][[n]])==1)
      ans[[n]] <- scalar(fit[[section]],n)
  needed <- c('observed_effect','observed_effect_se','observed_effect_p','corrected_effect','corrected_effect_se','corrected_effect_p','p_difference','m_IVs','h2_exp','h2_out')
  for(n in setdiff(needed,names(ans))) ans[[n]]<-NA_real_
  z<-as.data.table(ans)
  z[,`:=`(observed_ci_lower=observed_effect-1.96*observed_effect_se,observed_ci_upper=observed_effect+1.96*observed_effect_se,
    corrected_ci_lower=corrected_effect-1.96*corrected_effect_se,corrected_ci_upper=corrected_effect+1.96*corrected_effect_se,
    effect_change=corrected_effect-observed_effect,
    sign_changed=sign(corrected_effect)!=sign(observed_effect))]
  z[,valid_correction:=is.finite(corrected_effect) & is.finite(corrected_effect_se) & corrected_effect_se>0 &
    is.finite(corrected_effect_p) & corrected_effect_p>=0 & corrected_effect_p<=1 & h2_exp>0 & h2_out>0 & m_IVs>=3]
  z[is.na(valid_correction),valid_correction:=FALSE]
  z
}
result_folder <- function(trait1, trait2) {
  label <- function(x) paste(gsub("[^A-Za-z0-9_.-]", "_", x), collapse = "+")
  paste(label(trait1), label(trait2), sep = "_")
}

# tempfile() inside MRlap/PLINK uses R's session tempdir, fixed at startup.
# Launch a worker with TMPDIR/TMP/TEMP set BEFORE R starts (also from RStudio).
run_with_output_temp <- function() {
  root <- file.path(outdir, 'temp')
  dir.create(root, recursive=TRUE, showWarnings=FALSE)
  root <- normalizePath(root, winslash='/', mustWork=TRUE)
  current <- normalizePath(tempdir(), winslash='/', mustWork=TRUE)
  compare <- function(x) if (.Platform$OS.type == 'windows') tolower(x) else x
  if (startsWith(compare(current), paste0(compare(root), '/'))) return(NULL)
  if (identical(Sys.getenv('MRLAP_OUTPUT_TEMP_WORKER'), '1'))
    stop('Worker tempdir is outside outdir: ', current)
  job <- tempfile('worker_', tmpdir=root)
  dir.create(job)
  # Snapshot current settings, including edits made after source() in RStudio.
  bindings <- c('win','dir0','outdir','data_dirs','trait1','trait2','direction',
    'study_total_n','ld_dir','hm3','plink','ld_prefix','p_cut','clump_kb','clump_r2',
    'mr_reverse','seed','select_traits','clean_input','scalar','summarize_fit',
    'result_folder','run_with_output_temp','main')
  state <- file.path(job, 'state.rds')
  answer <- file.path(job, 'return.rds')
  runner <- file.path(job, 'worker.R')
  saveRDS(list(bindings=mget(bindings, envir=environment(main)), libraries=.libPaths()), state)
  writeLines(c(
    'args <- commandArgs(TRUE)',
    'state <- readRDS(args[1])',
    '.libPaths(state$libraries)',
    'invisible(list2env(state$bindings, envir=.GlobalEnv))',
    'rm(state)',
    'saveRDS(main(), args[2])'
  ), runner)
  vars <- c('TMPDIR','TMP','TEMP','MRLAP_OUTPUT_TEMP_WORKER')
  old <- Sys.getenv(vars, unset=NA_character_)
  on.exit({
    for (v in vars) {
      if (is.na(old[[v]])) Sys.unsetenv(v) else
        do.call(Sys.setenv, setNames(list(old[[v]]), v))
    }
  }, add=TRUE)
  Sys.setenv(TMPDIR=root, TMP=root, TEMP=root, MRLAP_OUTPUT_TEMP_WORKER='1')
  message('Starting MRLAP worker; temporary files: ', root)
  rscript <- file.path(R.home('bin'), if (.Platform$OS.type=='windows') 'Rscript.exe' else 'Rscript')
  status <- system2(rscript, c('--vanilla', shQuote(runner), shQuote(state), shQuote(answer)))
  if (status != 0L || !file.exists(answer)) stop('MRLAP worker failed; inspect ', job)
  list(result=readRDS(answer))
}

main <- function() {
  # Windows shell() uses /c; inherited Git Bash R_SHELL/COMSPEC can reject it.
  # Apply in both parent and worker, restoring the caller's environment on exit.
  if (.Platform$OS.type == 'windows') {
    shell_vars <- c('R_SHELL','COMSPEC')
    old_shell <- Sys.getenv(shell_vars, unset=NA_character_)
    on.exit({
      for (v in shell_vars) {
        if (is.na(old_shell[[v]])) Sys.unsetenv(v) else
          do.call(Sys.setenv, setNames(list(old_shell[[v]]), v))
      }
    }, add=TRUE)
    cmd <- file.path(Sys.getenv('SystemRoot', unset='C:/Windows'), 'System32', 'cmd.exe')
    if (!file.exists(cmd)) stop('Windows command processor not found: ', cmd)
    cmd <- normalizePath(cmd, winslash='\\', mustWork=TRUE)
    Sys.setenv(R_SHELL=cmd, COMSPEC=cmd)
  }
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  worker <- run_with_output_temp()
  if (!is.null(worker)) return(invisible(worker$result))
  message('R temporary directory: ', tempdir())

  pkgs <- c('data.table','R.utils','MRlap')
  missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop('Install required packages first: ',paste(missing,collapse=', '),
    '; MRlap: remotes::install_github("n-mounier/MRlap")')
  library(data.table)
  expected <- c('MR_plink','MR_bfile','MR_reverse','MR_threshold','MR_pruning_LD')
  if(!all(expected %in% names(formals(MRlap::MRlap)))) stop('Update MRlap: installed API is incompatible')
  if(!direction %in% c('forward','reverse','both')) stop('Invalid direction')
  if(any(!is.finite(study_total_n)|study_total_n<=0) || anyDuplicated(names(study_total_n))) stop('Invalid study_total_n')
  required <- c(hm3,plink,paste0(ld_prefix,c('.bed','.bim','.fam')),
    file.path(ld_dir,paste0(1:22,'.l2.ldscore.gz')),file.path(ld_dir,paste0(1:22,'.l2.M_5_50')))
  if(any(!file.exists(required))) stop('Missing references/tools: ',paste(required[!file.exists(required)],collapse='; '))
  registry <- rbindlist(lapply(names(data_dirs),function(g) {
    base<-data_dirs[[g]]
    if(!dir.exists(base)) stop('Missing input directory: ',base)
    ids<-sort(list.dirs(base,recursive=FALSE,full.names=FALSE))
    files<-file.path(base,ids,'gwas',paste0(ids,'.gz')); keep<-file.exists(files)
    data.table(group=g,id=ids[keep],trait_key=paste(g,ids[keep],sep='/'),file=files[keep])
  }))
  setnames(registry,"trait_key","key")
  a<-select_traits(trait1,registry); b<-select_traits(trait2,registry)
  if(length(intersect(a$key,b$key))) stop('Selections overlap')
  base<-CJ(trait1_key=a$key,trait2_key=b$key)
  pairs<-rbindlist(list(if(direction %in% c('forward','both')) copy(base)[,`:=`(direction='forward',exposure_key=trait1_key,outcome_key=trait2_key)],
    if(direction %in% c('reverse','both')) copy(base)[,`:=`(direction='reverse',exposure_key=trait2_key,outcome_key=trait1_key)]))
  pairs[,pair_id:=seq_len(.N)]
  # Fixed trait1_trait2 result folder; no timestamp or random suffix.
  run_dir <- file.path(outdir, result_folder(trait1, trait2))
  dir.create(run_dir,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(run_dir)) stop('Cannot create output directory: ',run_dir)
  input_dir<-file.path(run_dir,'inputs')
  dir.create(input_dir,showWarnings=FALSE)
  fwrite(pairs,file.path(run_dir,'planned_pairs.csv'))
  saveRDS(list(study_total_n=study_total_n,p_cut=p_cut,clump_kb=clump_kb,clump_r2=clump_r2,
    MR_reverse=mr_reverse,seed=seed,MRlap_version=as.character(packageVersion('MRlap'))),file.path(run_dir,'settings.rds'))
  writeLines(capture.output(sessionInfo()),file.path(run_dir,'sessionInfo.txt'))
  # One preparation per selected trait in this run; full SNP coverage retained.
  prepared<-list(); audits<-list(); prep_errors<-list()
  for(k in unique(c(pairs$exposure_key,pairs$outcome_key))) {
    message('Prepare ',k)
    prepared[[k]]<-tryCatch({
      f<-registry$file[match(k,registry$key)]
      d<-fread(f,showProgress=FALSE)
      x<-clean_input(d,k)
      audits[[k]]<-x$audit
      target<-file.path(input_dir,paste0(gsub('/','__',k,fixed=TRUE),'.tsv.gz'))
      fwrite(x$data,target,sep='\t',compress='gzip')
      fwrite(rbindlist(audits),file.path(run_dir,'input_qc.csv'))
      rm(d,x);gc();target
    },error=function(e) {prep_errors[[k]]<<-conditionMessage(e);NA_character_})
  }
  results<-list();failures<-list()
  for(i in seq_len(nrow(pairs))) {
    pair<-pairs[i]; message(i,'/',nrow(pairs),' ',pair$exposure_key,' -> ',pair$outcome_key)
    pair_dir<-file.path(run_dir,paste0(sprintf('%04d',i),'_',gsub('/','__',pair$exposure_key,fixed=TRUE),'_to_',gsub('/','__',pair$outcome_key,fixed=TRUE)))
    dir.create(pair_dir,showWarnings=FALSE)
    warnings_seen<-character()
    z<-tryCatch({
      x<-prepared[[pair$exposure_key]]; y<-prepared[[pair$outcome_key]]
      if(is.na(x)||is.na(y)) stop('Input preparation failed: ',paste(unlist(prep_errors[c(pair$exposure_key,pair$outcome_key)]),collapse='; '))
      fit<-(function() {
        old<-setwd(pair_dir);on.exit(setwd(old),add=TRUE)
        log<-file('console.log','wt');sink(log);sink(log,type='message')
        on.exit({sink(type='message');sink();close(log)},add=TRUE)
        set.seed(seed+i)
        withCallingHandlers(MRlap::MRlap(exposure=x,exposure_name='exposure',outcome=y,outcome_name='outcome',
          ld=normalizePath(ld_dir),hm3=normalizePath(hm3),MR_threshold=p_cut,
          MR_pruning_dist=clump_kb,MR_pruning_LD=clump_r2,MR_reverse=mr_reverse,
          MR_plink=normalizePath(plink),MR_bfile=normalizePath(ld_prefix,mustWork=FALSE),save_logfiles=TRUE,verbose=TRUE),
          warning=function(w) warnings_seen<<-c(warnings_seen,conditionMessage(w)))
      })()
      saveRDS(fit,file.path(pair_dir,'MRlap_full.rds'))
      fwrite(data.table(SNP=as.character(fit$MRcorrection$IVs)),file.path(pair_dir,'instruments.csv'))
      ans<-cbind(pair,summarize_fit(fit))
      ans[,`:=`(exploratory=exposure_key %in% c('ses/cog','ses/noncog') | outcome_key %in% c('ses/cog','ses/noncog'),
        warnings=paste(unique(warnings_seen),collapse=' | '))]
      fwrite(ans,file.path(pair_dir,'result.csv'));ans
    },error=function(e) {
      failures[[length(failures)+1L]]<<-cbind(pair,error=conditionMessage(e))
      writeLines(conditionMessage(e),file.path(pair_dir,'error.txt'));NULL
    })
    if(!is.null(z)) results[[length(results)+1L]]<-z
    if(length(failures)) fwrite(rbindlist(failures,fill=TRUE),file.path(run_dir,'failures.csv'))
    if(length(results)) fwrite(rbindlist(results,fill=TRUE),file.path(run_dir,'results_partial.csv'))
    gc()
  }
  if(!length(results)) stop('All pairs failed; inspect ',run_dir)
  res<-rbindlist(results,fill=TRUE)
  # Match UVMR family scope: each SES trait x direction; planned failures count.
  res[,c('corrected_FDR','difference_FDR'):= {
    this_direction <- .BY$direction; this_family <- .BY$trait2_key
    planned<-nrow(pairs[direction==this_direction & trait2_key==this_family])
    cp<-ifelse(valid_correction,corrected_effect_p,NA_real_)
    dp<-ifelse(valid_correction & is.finite(p_difference) & p_difference>=0 & p_difference<=1,p_difference,NA_real_)
    list(p.adjust(cp,'BH',n=planned),p.adjust(dp,'BH',n=planned))
  },by=.(direction,trait2_key)]
  fwrite(res,file.path(run_dir,'mrlap_results.csv'))
  fwrite(res[valid_correction & corrected_FDR<0.05],file.path(run_dir,'mrlap_hits.csv'))
  fwrite(res[valid_correction & difference_FDR<0.05],file.path(run_dir,'mrlap_correction_differences.csv'))
  message('Results: ',run_dir)
  invisible(res)
}
if(sys.nframe()==0L) main()
# When using RStudio: source('s2_2_mrlap.R'); main()
