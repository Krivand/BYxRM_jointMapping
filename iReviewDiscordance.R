# Figure 3 eligibility, study mapping and LOD validation from iReviewFrankPower.R
# at e9ac54c4ae5cfed080071003b23b6864fd157117. Retain original source row IDs across targets.
root = "/PHShome/kv1026/p05"
args = c(root, "unused", "thresholds")
out = "."
for (pkg in c("GenomicRanges", "IRanges")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing package: ", pkg)
}
read_tsv = function(path) {
  read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
}
load_object = function(path, name) {
  env = new.env(parent = emptyenv())
  found = load(path, envir = env)
  if (!(name %in% found)) stop("Missing object ", name, " in ", path)
  env[[name]]
}
write_tsv = function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}
interval_padding_bp = 10000L

normalize_yeast_chr = function(x) {

  x = toupper(trimws(as.character(x)))
  x = sub("^CHR", "", x)

  roman = c(
    "I", "II", "III", "IV",
    "V", "VI", "VII", "VIII",
    "IX", "X", "XI", "XII",
    "XIII", "XIV", "XV", "XVI"
  )

  idx = match(x, roman)
  use = !is.na(idx)
  x[use] = as.character(idx[use])
  x
}

make_frank_qtl_granges = function(qtls, pad = interval_padding_bp) {

  required = c(
    "gene_ID",
    "CI_chr",
    "CI_min_base",
    "CI_max_base",
    "cor_coef"
  )
  missing = setdiff(required, colnames(qtls))
  if (length(missing) > 0L) {
    stop("Frank QTL table missing: ", paste(missing, collapse = ", "))
  }

  left = suppressWarnings(as.numeric(qtls$CI_min_base))
  right = suppressWarnings(as.numeric(qtls$CI_max_base))
  if (any(!is.finite(left) | !is.finite(right))) {
    stop("Non-finite Frank QTL confidence intervals encountered.")
  }

  seq_key = paste(
    normalize_yeast_chr(qtls$CI_chr),
    qtls$gene_ID,
    sep = "_"
  )
  strand = ifelse(
    qtls$cor_coef > 0,
    "+",
    ifelse(qtls$cor_coef < 0, "-", "*")
  )

  GenomicRanges::GRanges(
    seqnames = seq_key,
    ranges = IRanges::IRanges(
      start = pmax(1, pmin(left, right) - as.integer(pad)),
      end = pmax(left, right) + as.integer(pad)
    ),
    strand = strand
  )
}

make_technical_marker_ranges = function(chr_features) {

  technical_orf = c(
    LEU2 = "YCL018W",
    MAT = "YCR039C",
    URA3 = "YEL021W",
    AMN1 = "YBR158W",
    KRE33 = "YNL132W"
  )

  idx = match(unname(technical_orf), chr_features$Feature_Name)
  if (any(is.na(idx))) {
    stop(
      "Technical-marker ORFs missing from chrFeatures: ",
      paste(names(technical_orf)[is.na(idx)], collapse = ", ")
    )
  }

  left = as.numeric(chr_features$Start_Coordinate[idx])
  right = as.numeric(chr_features$Stop_Coordinate[idx])

  gr = GenomicRanges::GRanges(
    seqnames = normalize_yeast_chr(chr_features$Chromosome[idx]),
    ranges = IRanges::IRanges(
      start = pmin(left, right),
      end = pmax(left, right)
    )
  )
  names(gr) = names(technical_orf)
  gr
}

frank_technical_markers = function() {

  standard = c("LEU2", "URA3", "AMN1", "MAT")

  list(
    Brem_2002 = standard,
    Brem_2005 = standard,
    SmithEth_2008 = standard,
    SmithGlc_2008 = standard,
    Khan_2009 = standard,
    Foss_2011 = standard,
    Picotti_2013 = standard,
    GrossbachRNA_2022 = standard,
    GrossbachPRT_2022 = standard,
    Albert_2018 = c("MAT", "KRE33")
  )
}

prepare_figure3_query_qtls = function(
  query,
  target,
  qtl_by_study,
  studies,
  technical_marker_ranges,
  pad = interval_padding_bp
) {

  target_genes = colnames(studies[[target]]$pheno)
  query_qtls = qtl_by_study[[query]]
  query_qtls = query_qtls[
    query_qtls$gene_ID %in% target_genes,
    ,
    drop = FALSE
  ]

  tech_list = frank_technical_markers()
  exclude_markers = setdiff(
    tech_list[[query]],
    tech_list[[target]]
  )

  if (nrow(query_qtls) > 0L && length(exclude_markers) > 0L) {

    left = as.numeric(query_qtls$CI_min_base)
    right = as.numeric(query_qtls$CI_max_base)

    query_chr_gr = GenomicRanges::GRanges(
      seqnames = normalize_yeast_chr(query_qtls$CI_chr),
      ranges = IRanges::IRanges(
        start = pmax(1, pmin(left, right) - as.integer(pad)),
        end = pmax(left, right) + as.integer(pad)
      )
    )

    technical_overlap = suppressWarnings(
      GenomicRanges::countOverlaps(
        query_chr_gr,
        technical_marker_ranges[exclude_markers],
        ignore.strand = TRUE
      )
    ) > 0L

    query_qtls = query_qtls[
      !technical_overlap,
      ,
      drop = FALSE
    ]
  }

  query_qtls
}

same_direction_detection = function(abs_r, n, lod) {

  if (any(!is.finite(abs_r)) || any(abs_r <= 0 | abs_r >= 1)) {
    stop("Effect magnitudes must satisfy 0 < abs_r < 1.")
  }
  if (length(n) != 1L || !is.finite(n) || n <= 2) {
    stop("n must be one finite scalar greater than 2.")
  }

  if (!(length(lod) %in% c(1L, length(abs_r))) ||
      any(!is.finite(lod)) || any(lod <= 0)) stop("Invalid LOD thresholds.")
  rcrit = sqrt(pmax(0, 1 - 10 ^ (-2 * lod / n)))
  df = n - 2
  tcrit = rcrit * sqrt(df / (1 - rcrit ^ 2))
  ncp = abs_r * sqrt((n - 1) / (1 - abs_r ^ 2))

  out = stats::pt(
    tcrit,
    df = df,
    ncp = ncp,
    lower.tail = FALSE
  )
  if (any(!is.finite(out))) stop("Non-finite detection probability.")
  pmax(0, pmin(1, out))
}


metadata = read.csv(file.path(root, "raw/studyMetadata.csv"),
                     stringsAsFactors = FALSE)
metadata = metadata[metadata$mapping_approach == "QTL" &
                    metadata$study != "AlbertAlt_2018", ]
if (nrow(metadata) != 10L || anyDuplicated(metadata$study)) {
  stop("Expected 10 unique individual datasets.")
}
studies = load_object(file.path(root, "imed/studies.rda"), "studies")
frank = load_object(file.path(root, "imed/Frank/qtls_list_260204.rda"), "qtls_list")
name_map = c(
  Brem_2002 = "Brem_2002", Brem_2005 = "Brem_2005",
  SmithEth_2008 = "Smith_2008_Ethanol", SmithGlc_2008 = "Smith_2008_Glucose",
  Khan_2009 = "Khan_2009", Foss_2011 = "Foss_2011",
  Picotti_2013 = "Picotti_2013", Albert_2018 = "Albert_2018",
  GrossbachRNA_2022 = "Grossbach_2022_mRNA",
  GrossbachPRT_2022 = "Grossbach_2022_protein"
)
stopifnot(setequal(metadata$study, names(name_map)),
          all(metadata$study %in% names(studies)),
          all(name_map %in% names(frank)))
qtl_by_study = lapply(name_map, function(x) frank[[x]])
qtl_by_study = lapply(qtl_by_study,function(x) {
  x$query_id = seq_len(nrow(x))
  x
})
technical = make_technical_marker_ranges(
  load_object(file.path(root, "raw/chrFeatures.rda"), "chrFeatures")
)

# Reuse the existing audit, but verify its exact log records and completed calls.
audit_dir = if (length(args) == 3L) args[[3]] else file.path(root, "asys/review/power")
thresholds = read_tsv(file.path(audit_dir, "threshold_full_first_pass_by_study_chr.tsv"))
calls = read_tsv(file.path(audit_dir, "threshold_selected_full_calls.tsv"))
required = c("study", "chromosome_number", "lod", "line_number", "call", "available")
stopifnot(all(required %in% names(thresholds)))
key = paste(thresholds$study, thresholds$chromosome_number, sep = "::")
expected = expand.grid(study = metadata$study, chromosome_number = 1:16)
stopifnot(nrow(thresholds) == 160L, !anyDuplicated(key),
          setequal(key, paste(expected$study, expected$chromosome_number, sep = "::")),
          all(thresholds$available), all(is.finite(thresholds$lod)),
          all(thresholds$lod > 0),
          nrow(calls) == 10L, !anyDuplicated(calls$study),
          setequal(calls$study, metadata$study),
          all(calls$mode == "f"), all(is.finite(calls$finish_line)))
log_lines = readLines(file.path(root, "logs/iRemapAll.out"), warn = FALSE)
stopifnot(all(thresholds$line_number >= 1),
          all(thresholds$line_number <= length(log_lines)))
audit_lines = log_lines[thresholds$line_number]
stopifnot(all(grepl("FDR Thresh 5%", audit_lines, fixed = TRUE)))
logged_lod = suppressWarnings(as.numeric(sub(
  ".*FDR Thresh 5%[[:space:]]+([-+0-9.eE]+).*$", "\\1", audit_lines
)))
stopifnot(all(is.finite(logged_lod)),
          max(abs(logged_lod - thresholds$lod)) < 1e-10)
ci = match(thresholds$study, calls$study)
stopifnot(all(thresholds$call == calls$call[ci]),
          all(thresholds$line_number > calls$start_line[ci]),
          all(thresholds$line_number < calls$finish_line[ci]))

# Fixed-effect power engine checks. These verify identities, not real-data output.
stopifnot(abs(same_direction_detection(sqrt(0.025), 1012, 3.03) -
              0.91038) < 0.001)
stopifnot(same_direction_detection(0.2, 100, 7) <
          same_direction_detection(0.2, 100, 2))

pairs = expand.grid(query = metadata$study, target = metadata$study,
                    stringsAsFactors = FALSE)
pairs = pairs[pairs$query != pairs$target, ]

build_pair = function(i) {
  query = pairs$query[i]
  target = pairs$target[i]
  q = prepare_figure3_query_qtls(query,target,qtl_by_study,studies,technical)
  stopifnot(nrow(q)>0,!anyDuplicated(q$query_id))
  obs = suppressWarnings(GenomicRanges::countOverlaps(make_frank_qtl_granges(q),
    make_frank_qtl_granges(qtl_by_study[[target]]),ignore.strand=FALSE))>0
  chr = normalize_yeast_chr(q$CI_chr)
  lod = thresholds$lod[match(paste(target,chr,sep="::"),key)]
  n = nrow(studies[[target]]$pheno)
  r = abs(q$cor_coef)
  stopifnot(all(is.finite(lod)),all(r>0 & r<1),n>2)
  data.frame(pair=i,id=paste(query,q$query_id,sep=":"),gene=as.character(q$gene_ID),
    obs=as.integer(obs),n=n,lod=lod,r=r)
}
dat = do.call(rbind,lapply(seq_len(nrow(pairs)),build_pair))
rm(studies,frank,qtl_by_study,log_lines)
invisible(gc())
idx = function(x) match(x,metadata$study)
pairs$from = as.character(metadata$analyte[idx(pairs$query)])
pairs$to = as.character(metadata$analyte[idx(pairs$target)])
pairs$medium_same = as.integer(metadata$medium[idx(pairs$query)]==metadata$medium[idx(pairs$target)])
pairs$cross = as.integer(pairs$from!=pairs$to)
stopifnot(nrow(pairs)==90,sum(pairs$cross)==48,!anyNA(pairs))

# The estimand is the deficit in mean directional rediscovery, in probability units.
# Partial out fixed query and target effects and medium agreement before testing.
design = function(pairs,dat) {
  n = tabulate(dat$pair,nbins=nrow(pairs))
  stopifnot(all(n>0),!anyDuplicated(dat[c("pair","id")]))
  avg = function(x) as.vector(rowsum(x,dat$pair,reorder=TRUE))/n
  pairs$n = n
  pairs$observed = avg(dat$obs)
  X = model.matrix(~query+target+medium_same,pairs)
  residual = qr.resid(qr(X),pairs$cross)
  w = -residual/sum(residual^2)
  stopifnot(max(abs(crossprod(X,w)))<1e-8,abs(sum(w*pairs$cross)+1)<1e-8)
  dyad = with(pairs,paste(pmin(query,target),pmax(query,target),sep="/"))
  stopifnot(all(table(dyad) %in% 1:2),!anyDuplicated(pairs[c("query","target")]))
  list(pairs=pairs,w=w,X=X,dyad=dyad,avg=avg)
}

# Keep both directions of each study pair together in the wild bootstrap.
# The empirical model perturbs the contrast, without adding binomial noise twice.
calibrate = function(d,dat,scale) {
  p = d$pairs
  same = p$cross==0
  r = dat$r*scale
  df = dat$n-2
  tcrit = sqrt(df*expm1(2*log(10)*dat$lod/dat$n))
  delta = r*sqrt((dat$n-1)/(1-r^2))
  shared = pt(tcrit,df,ncp=delta,lower.tail=FALSE)
  absent = pt(tcrit,df,lower.tail=FALSE)
  reversed = pt(-tcrit,df,ncp=delta)
  stopifnot(all(is.finite(shared+absent+reversed)),all(shared>=absent-1e-8),
            all(reversed<=absent+1e-8))
  # Fit an overall retention probability from the retained same-product pairs only.
  # Apply it to signal above the chance floor. Reversal retains the opposite tail.
  raw = d$avg(shared)
  floor_p = d$avg(absent)
  retention = sum(p$observed[same]-floor_p[same])/sum(raw[same]-floor_p[same])
  stopifnot(retention>0,retention<=1)
  base = absent+retention*(shared-absent)
  rev = absent+retention*(reversed-absent)
  mu = d$avg(base)
  observed = sum(d$w*(p$observed-mu))
  # Center the empirical errors after removing the estimated product deficit.
  # HC2 leverage adjustment and one common random sign per reciprocal dyad.
  Q = qr(cbind(d$X,p$cross))
  h = rowSums(qr.Q(Q)[,seq_len(Q$rank),drop=FALSE]^2)
  err = qr.resid(Q,p$observed-mu)/sqrt(1-h)
  block = as.vector(rowsum(d$w*err,d$dyad))
  w = d$w[dat$pair]/p$n[dat$pair]
  cross = p$cross[dat$pair]==1
  loss = cbind(absent=absent-base,reversed=rev-base)*w
  loss[!cross,] = 0
  aggregate_loss = function(id) rowsum(loss[cross,,drop=FALSE],id[cross],reorder=FALSE)
  list(base=base,absent=absent,rev=rev,w=w,block=block,observed=observed,
       by_id=aggregate_loss(dat$id),by_gene=aggregate_loss(dat$gene),
       cross=which(cross),id=match(dat$id,unique(dat$id)),retention=retention,
       diag=data.frame(p,scale=scale,raw=raw,calibrated=mu,weight=d$w,leverage=h))
}

# A random uniform per query QTL assigns discordance jointly across eligible targets.
# Accumulate the change at each 1% increment, reusing draws along each curve.
path = function(m,bin) {
  out = matrix(0,101,2)
  g = rowsum(m,bin,reorder=TRUE)
  out[as.integer(rownames(g))+1L,] = g
  cbind(cumsum(out[,1]),cumsum(out[,2]))
}
draw_batch = function(a,b,seed) {
  set.seed(seed)
  out = matrix(0,b,606)
  j = a$cross
  n_id = max(a$id)
  for(i in seq_len(b)) {
    noise = sum(a$block*(2*sample.int(2L,length(a$block),TRUE)-3))
    main = noise+path(a$by_id,sample.int(100L,nrow(a$by_id),TRUE))
    gene = noise+path(a$by_gene,sample.int(100L,nrow(a$by_gene),TRUE))
    # A separate benchmark with conditionally independent detection per target.
    u = runif(length(a$base))
    hit = u<a$base
    start = sum(a$w*(hit-a$base))
    bin = sample.int(100L,n_id,TRUE)[a$id[j]]
    change = cbind((u[j]<a$absent[j])-hit[j],(u[j]<a$rev[j])-hit[j])*a$w[j]
    independent = start+path(change,bin)
    out[i,] = c(main,gene,independent)
  }
  out
}

summarize = function(x,a,scale) {
  stopifnot(ncol(x)==606,all(is.finite(x)))
  # Independent calibration draws set a one-sided 5% critical value.
  cal = seq_len(nrow(x)/2)
  test = x[-cal,,drop=FALSE]
  curves = lapply(1:6,function(k) {
    j = (k-1)*101+1:101
    cutoff = unname(quantile(x[cal,j[1]],.95,type=1))
    power = colMeans(test[,j,drop=FALSE]>cutoff)
    data.frame(scale=scale,noise=rep(c("dyad","dyad_gene","independent"),each=2)[k],
      scenario=c("absent","reversed")[1+(k-1)%%2],fraction=(0:100)/100,
      power=power,mcse=sqrt(power*(1-power)/nrow(test)),retention=a$retention,
      cutoff=cutoff,observed_deficit=a$observed,
      p=(1+sum(test[,j[1]]>=a$observed))/(1+nrow(test)))
  })
  do.call(rbind,curves)
}


# Apply the minimum separately to each direction after Figure 3 exclusions.
restrict_pairs = function(pairs,dat,minimum) {
  counts = tabulate(dat$pair,nbins=nrow(pairs))
  keep = which(counts>=minimum)
  ids = match(dat$pair,keep)
  dat = dat[!is.na(ids),,drop=FALSE]
  dat$pair = ids[!is.na(ids)]
  stopifnot(all(tabulate(dat$pair,nbins=length(keep))==counts[keep]))
  list(pairs=pairs[keep,,drop=FALSE],dat=dat)
}
minimum = as.integer(Sys.getenv("MIN_QUERY_QTLS","1"))
stopifnot(minimum %in% c(1L,10L))
filtered = restrict_pairs(pairs,dat,minimum)
pairs = filtered$pairs
dat = filtered$dat
rm(filtered)
d = design(pairs,dat)
cat("Minimum query QTLs",minimum,"directed comparisons",nrow(pairs),"\n")
print(table(table(d$dyad)))
if(minimum==10L) stopifnot(nrow(pairs)==84L,sum(pairs$cross)==45L,min(d$pairs$n)>=10L)
if(minimum==1L) stopifnot(nrow(pairs)==90L,all(table(d$dyad)==2L))
cat("Observed rediscovery by direction\n")
print(aggregate(observed~from+to,d$pairs,mean))
print(summary(d$pairs$n))
cat("Distinct queries:",length(unique(dat$id)),"eligible records:",nrow(dat),"\n")
write_tsv(d$pairs,"observed.tsv")
curves = details = list()
for (k in 1:2) {
  scale = c(1,.8)[k]
  a = calibrate(d,dat,scale)
  # Verify upper-tail calculation against the published workflow on every pair.
  for(j in seq_len(nrow(pairs))) {
    i = which(dat$pair==j)
    ref = same_direction_detection(dat$r[i]*scale,dat$n[i[1]],dat$lod[i])
    stopifnot(abs(mean(ref)-a$diag$raw[j])<1e-7)
  }
  cat("Scale",scale,"raw mean",mean(a$diag$raw),"observed mean",mean(d$pairs$observed),
      "retention",a$retention,"\n")
  details[[k]] = a$diag
  runner = function(i) draw_batch(a,500L,20261218L+i)
  t0 = proc.time()[3]
  first = runner(1L)
  cat("First 500 draws, seconds",proc.time()[3]-t0,"\n")
  jobs = parallel::mclapply(2:40,runner,mc.cores=8L,mc.preschedule=FALSE,mc.set.seed=FALSE)
  stopifnot(all(vapply(jobs,is.matrix,logical(1))))
  x = do.call(rbind,c(list(first),jobs))
  stopifnot(nrow(x)==20000L,max(abs(x[,101]-x[,1]-sum(a$by_id[,1])))<1e-7)
  curves[[k]] = summarize(x,a,scale)
  cat("Completed scale",scale,"\n")
}
all_curves = do.call(rbind,curves)
stopifnot(nrow(all_curves)==1212L)
all_curves$min_query_qtls = minimum
tab = do.call(rbind,lapply(split(all_curves,interaction(all_curves$scale,all_curves$noise,all_curves$scenario)),function(x) {
  i = which(x$power>=.8)[1]
  data.frame(x[1,c("min_query_qtls","scale","noise","scenario","retention","observed_deficit","p","cutoff")],
    null_rate=x$power[1],f80=x$fraction[i],at_f80=x$power[i],power_at_100=tail(x$power,1))
}))
print(tab,row.names=FALSE)
write_tsv(tab,"thresholds.tsv")
write_tsv(do.call(rbind,details),"calibration.tsv")
write_tsv(all_curves,"curves.tsv")
cat("Completed 10,000 calibration and 10,000 evaluation replicates per scale\n")
print(sessionInfo())
