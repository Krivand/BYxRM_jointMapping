check_v = function(V) {
    stopifnot(is.matrix(V), all(is.finite(V)), max(abs(V-t(V))) < 1e-8,
              max(abs(diag(V)-1)) < 1e-8, min(eigen(V, symmetric=TRUE)$values) > 1e-6)
    V
}

# Generalized errors-in-variables slope through the origin. Profile out one
# signed scalar per strong association. The anchor fixes the common units.
estimate_scale = function(B, S, V, anchor) {
    ok = is.finite(B) & is.finite(S) & S>0
    stopifnot(nrow(B)>=30, identical(dim(B),dim(S)), min(colSums(ok))>=5, min(rowSums(ok))>=2)
    blocks = lapply(split(seq_len(nrow(B)),drop(ok %*% 2^seq_len(ncol(B)))),function(i) {
        j = which(ok[i[1],])
        list(j=j, P=solve(V[j,j]), Y=B[i,j,drop=FALSE]/S[i,j,drop=FALSE], inv=1/S[i,j,drop=FALSE])
    })
    free = setdiff(seq_len(ncol(B)),anchor)
    calc = function(par) {
        a = rep(1,ncol(B))
        a[free] = exp(par)
        value = 0
        grad = numeric(ncol(B))
        for (b in blocks) {
            j = b$j
            T = sweep(b$inv,2,a[j],"*")
            W = T %*% b$P
            theta = rowSums(W*b$Y)/rowSums(W*T)
            R = b$Y - T*theta
            RP = R %*% b$P
            value = value+sum(R*RP)
            grad[j] = grad[j]-2*colSums(RP*T*theta)
        }
        list(value=value/nrow(B),gradient=grad[free]/nrow(B))
    }
    # deterministic multi-start, with broad bounds used only to detect failure
    starts = list(rep(0,length(free)), log(sqrt(colMeans(B^2,na.rm=TRUE)/colMeans(B^2,na.rm=TRUE)[anchor]))[free])
    fits = lapply(starts,function(x) optim(pmax(log(.05),pmin(log(20),x)),
        function(p) calc(p)$value, function(p) calc(p)$gradient,
        method="L-BFGS-B", lower=rep(log(.05),length(free)), upper=rep(log(20),length(free)),
        control=list(factr=1e5,pgtol=1e-7,maxit=1000)))
    stopifnot(all(vapply(fits,function(f) f$convergence==0L,logical(1))))
    opt = fits[[which.min(vapply(fits,function(f) f$value,numeric(1)))]]
    stopifnot(max(abs(vapply(fits,function(f) f$value-opt$value,numeric(1)))) < 1e-5,
              all(opt$par > log(.05)+1e-4), all(opt$par < log(20)-1e-4),
              max(abs(calc(opt$par)$gradient)) < 1e-3)
    a = rep(1,ncol(B)); a[free] = exp(opt$par); names(a) = colnames(B)
    list(a=a,loss=opt$value,gradient_max=max(abs(calc(opt$par)$gradient)),n=nrow(B))
}

project_scalar = function(B,S,mask,V,a) {
    theta = err = rep(NA_real_,nrow(B))
    pattern = apply(mask,1,function(x) paste(as.integer(x),collapse=""))
    for (p in unique(pattern)) {
        ii = which(pattern==p); cc = which(mask[ii[1],])
        T = sweep(1/S[ii,cc,drop=FALSE],2,a[cc],"*")
        Y = B[ii,cc,drop=FALSE]/S[ii,cc,drop=FALSE]
        W = T %*% solve(V[cc,cc,drop=FALSE])
        precision = rowSums(W*T)
        theta[ii] = rowSums(W*Y)/precision
        err[ii] = 1/sqrt(precision)
    }
    stopifnot(all(is.finite(theta)),all(is.finite(err)),all(err>0))
    list(theta=theta,se=err)
}

# Fit a one-dimensional normal scale mixture to the GLS scalar projections.
# Separate selected and random-only rows so the simulation does not assign
# the all-variant signal distribution to selected lead associations.
scalar_mixture = function(x,s) {
    grid = c(0, exp(seq(log(max(min(s)/4,1e-5)),
                         log(max(2*max(abs(x)),max(s),.1)),length.out=30)))
    L = vapply(grid,function(t) dnorm(x,sd=sqrt(s^2+t^2),log=TRUE),numeric(length(x)))
    L = exp(L-apply(L,1,max))
    # mixSQP optimizes the finite mixture likelihood; no phenotype fitting.
    pi = mixsqp::mixsqp(L,control=list(verbose=FALSE))$x
    stopifnot(length(pi)==length(grid),all(is.finite(pi)),min(pi)>=-1e-10,abs(sum(pi)-1)<1e-6)
    pi = pmax(pi,0); pi=pi/sum(pi)
    post = sweep(L,2,pi,"*"); post=post/rowSums(post)
    stopifnot(all(is.finite(post)),max(abs(rowSums(post)-1))<1e-8)
    list(grid=grid,pi=pi,post=post)
}

draw_scalar = function(x,s,mix) {
    cum = mix$post
    for (j in 2:ncol(cum)) cum[,j] = cum[,j]+cum[,j-1]
    u = runif(length(x))
    k = pmin(ncol(cum),1L+rowSums(cum < u))
    tau2 = mix$grid[k]^2
    v = tau2*s^2/(tau2+s^2)
    m = tau2*x/(tau2+s^2)
    rnorm(length(x),m,sqrt(v))
}


classify = function(pm,lfsr,product) {
  calls = sign(pm)
  calls[!is.finite(lfsr) | lfsr>=.05 | !is.finite(pm)] = 0
  direction = function(x) {
    y = calls[,product==x,drop=FALSE]
    pos = rowSums(y>0)>0
    neg = rowSums(y<0)>0
    ifelse(pos & neg,2L,as.integer(pos)-as.integer(neg))
  }
  m = direction("mRNA")
  p = direction("protein")
  ifelse(m==0 & p==0,"undetected",ifelse(m==0,"protein_only",
    ifelse(p==0,"mRNA_only",ifelse(m==2 | p==2,"mixed",
      ifelse(m==p,"concordant","discordant")))))
}

posterior = function(B,S,g,V,alpha) {
  obs = is.finite(B) & is.finite(S) & S>0
  pm = lfsr = matrix(NA_real_,nrow(B),ncol(B),dimnames=dimnames(B))
  for (i in split(seq_len(nrow(B)),drop(obs %*% 2^seq_len(ncol(B))))) {
    j = which(obs[i[1],])
    stopifnot(length(j)>=2)
    prior = g
    prior$Ulist = lapply(g$Ulist,function(u) u[j,j,drop=FALSE])
    jj = if(length(i)==1L) rep(i,2L) else i
    bb = B[jj,j,drop=FALSE]
    ss = S[jj,j,drop=FALSE]
    rownames(bb) = rownames(ss) = NULL
    d = mash_set_data(bb,ss,V=V[j,j,drop=FALSE],alpha=alpha)
    f = mash(d,g=prior,fixg=TRUE,algorithm.version='R',pi_thresh=1e-10,verbose=FALSE)
    pm[i,j] = get_pm(f)[seq_along(i),,drop=FALSE]
    lfsr[i,j] = get_lfsr(f)[seq_along(i),,drop=FALSE]
  }
  stopifnot(all(is.finite(pm[obs])),all(is.finite(lfsr[obs])))
  list(pm=pm,lfsr=lfsr,call=classify(pm,lfsr,product))
}

score = function(x, bins=q$bin, index=ix, selected=focus) {
  stopifnot(length(index)==length(bins),!anyNA(x$call[selected]))
  print(table(bins,x$call[index],useNA="ifany"))
  print(table(x$call[selected]))
  sum(x$call[selected]=="discordant")
}

# Keep missing studies independent of observed sampling errors.
masked_v = function(ok,V) {
  out = array(V,c(ncol(ok),ncol(ok),nrow(ok)))
  for(j in seq_len(ncol(ok))) {
    i = which(!ok[,j])
    if(length(i)) {
      out[j,,i] = 0
      out[,j,i] = 0
      out[j,j,i] = 1
    }
  }
  out
}

# Marginalize over missing studies before evaluating each likelihood.
# Fit a single mixture across all patterns, keeping the same component order.
group_likelihood = function(y,s,V,expanded,likelihood) {
  ok = is.finite(y) & is.finite(s) & s>0
  patterns = split(seq_len(nrow(y)),drop(ok %*% 2^seq_len(ncol(y))))
  L = matrix(NA_real_,nrow(y),length(expanded))
  for (i in patterns) {
    j = which(ok[i[1],])
    u = lapply(expanded,function(x) x[j,j,drop=FALSE])
    rows = if(length(i)==1L) rep(i,2L) else i
    ell = likelihood(y[rows,j,drop=FALSE],s[rows,j,drop=FALSE],V[j,j,drop=FALSE],u)
    stopifnot(identical(dim(ell),c(length(rows),length(expanded))))
    L[i,] = exp(ell[seq_along(i),,drop=FALSE])
  }
  stopifnot(all(is.finite(L)),all(rowSums(L)>0))
  L
}

mash_loglik = function(y,s,V,u) {
  rownames(y) = rownames(s) = NULL
  d = mash_set_data(y,s,V=V,alpha=0)
  mashr:::calc_relative_lik_matrix(d,u,algorithm.version="Rcpp")$loglik_matrix
}

estimate_prior = function(y,s,V,U,validate=FALSE) {
  grid = mashr:::autoselect_grid(mash_set_data(y,s,alpha=0),sqrt(2))
  U = mashr:::normalize_Ulist(U)
  expanded = mashr:::expand_cov(U,grid,TRUE)
  if(validate) {
    # Compare the grouped likelihood to direct Gaussian densities for
    # each measurement pattern, including the point mass.
    ids = drop(is.finite(y) %*% 2^seq_len(ncol(y)))
    i = which(!duplicated(ids))
    sample_u = expanded[unique(round(seq(1,length(expanded),length.out=8)))]
    L0 = group_likelihood(y[i,,drop=FALSE],s[i,,drop=FALSE],V,sample_u,mash_loglik)
    for(k in seq_along(i)) {
      j = which(is.finite(y[i[k],]))
      obs = y[i[k],j]
      err = V[j,j]*tcrossprod(s[i[k],j])
      ll = vapply(sample_u,function(u) {
        R = chol(err+u[j,j])
        -sum(log(diag(R)))-sum(forwardsolve(t(R),obs)^2)/2
      },numeric(1))
      stopifnot(max(abs(exp(ll-max(ll))-L0[k,]/max(L0[k,])))<1e-6)
    }
    cat("Checked Gaussian likelihoods for",length(i),"measurement patterns\n")
  }
  L = group_likelihood(y,s,V,expanded,mash_loglik)
  prior = c(10,rep(1,ncol(L)-1))
  weights = mashr:::optimize_pi(L,prior=prior,optmethod="mixSQP",control=list())
  stopifnot(length(weights)==length(expanded),all(is.finite(weights)),min(weights)>=0)
  names(weights) = names(expanded)
  list(Ulist=U,grid=grid,usepointmass=TRUE,pi=weights)
}

if ("--self-test" %in% commandArgs(trailingOnly=TRUE)) {
  set.seed(122)
  product = c("mRNA","mRNA","protein","protein")
  x = rbind(c(1,1,-1,-1),c(1,-1,1,1),c(-1,-1,-1,-1),c(1,0,0,0),rep(0,4),c(0,0,1,1))
  p = ifelse(x==0,.05,.01)
  stopifnot(identical(unname(classify(x,p,product)),c("discordant","mixed","concordant","mRNA_only","undetected","protein_only")))
  n = 500
  a = c(1,1.5,.5,.75)
  B = tcrossprod(rnorm(n),a)
  S = matrix(runif(n*4,.02,.15),n)
  V = diag(4)*.8+.2
  Y = B + (matrix(rnorm(n*4),n) %*% chol(V))*S
  sc = estimate_scale(Y,S,V,1)$a
  stopifnot(max(abs(sc-a))<.04)
  stopifnot(max(abs(sweep(Y,2,sc,"/")/sweep(S,2,sc,"/")-Y/S))<1e-10)
  B[1:100,2] = NA
  z = project_scalar(B,S,is.finite(B),V,a)
  stopifnot(max(abs(z$theta-B[,1]))<1e-8)
  z = list(call=classify(x,p,product))
  stopifnot(score(z,rep("bin",6),1:6,c(1,3,4))==1L)
  Y[1:100,2] = NA
  Y[101:200,3] = NA
  stopifnot(max(abs(estimate_scale(Y,S,V,1)$a-a))<.04)
  W = masked_v(is.finite(Y),V)
  stopifnot(W[1,2,1]==0,W[2,2,1]==1,W[1,3,1]==.2,all(W[,,500]==V))
  Y[500,1:2] = NA
  U = list(diag(4)*0,diag(4),tcrossprod(a))
  density = function(y,s,v,u) {
    t(vapply(seq_len(nrow(y)),function(i) {
      vapply(u,function(w) {
        C = w + v*tcrossprod(s[i,])
        -log(det(C))/2 - sum(y[i,]*solve(C,y[i,]))/2
      },numeric(1))
    },numeric(length(u))))
  }
  test_rows = c(1,2,102,205,103,500)
  L = group_likelihood(Y[test_rows,],S[test_rows,],V,U,density)
  for(k in seq_along(test_rows)) {
    i = test_rows[k]
    j = which(is.finite(Y[i,]))
    ref = vapply(U,function(u) {
      R = chol(u[j,j]+V[j,j]*tcrossprod(S[i,j]))
      -sum(log(diag(R)))-sum(forwardsolve(t(R),Y[i,j])^2)/2
    },numeric(1))
    stopifnot(max(abs(L[k,]/max(L[k,])-exp(ref-max(ref))))<1e-8)
  }
  message("Sensitivity helper tests passed")
  quit(save="no", status=0)
}
library(mashr)
library(data.table)
setDTthreads(1)
options(warn=1)
base = "/PHShome/kv1026/p05/imed"
d = file.path(base,"mashr","ds_training")
read_fit = function(x) readRDS(file.path(d,paste0("ds_",x,".rds")))
object = function(path,name) {
  a = new.env()
  stopifnot(name %in% load(path,envir=a))
  a[[name]]
}
read_q = function(x) {
  nm = paste0("qtls_aug_analyte_",x)
  z = as.data.table(object(file.path(base,paste0(nm,".rda")),nm))
  unique(z[,.(gene=as.character(gene),marker=as.character(marker),bin=as.character(bin),scan=x)])
}
q = rbind(read_q("ixn"),read_q("geno"))
targets = unique(q[,.(gene,marker)])
key_of = function(x) paste(x$gene,x$marker,sep="::")
ix = match(key_of(q),key_of(targets))
focus = ix[q$scan=="ixn" & q$bin=="line cross"]
stopifnot(length(unique(focus))==37L,length(focus)==37L)
meta = read_fit("metadata_qtl")
studies = as.character(meta$study)
product = as.character(meta$analyte)
K = length(studies)
stopifnot(K==10L,!anyDuplicated(studies),all(product %in% c("protein","mRNA")))
fits = object(file.path(d,"ds_gene_fits_supported_analyte.rda"),"gene_fits")
extract = function(field) {
  x = vapply(studies,function(st) vapply(seq_len(nrow(targets)),function(i) {
    z = fits[[targets$gene[i]]][[st]][[field]]
    if (is.null(z)) return(NA_real_)
    unname(z[targets$marker[i]])
  },numeric(1)),numeric(nrow(targets)))
  rownames(x) = key_of(targets)
  x
}
E = extract("beta")
D = extract("se")
valid = is.finite(E) & is.finite(D) & D>0
keep = rowSums(valid[,product=="mRNA"])>0 & rowSums(valid[,product=="protein"])>0
print(table(q$bin,keep[ix]))
stopifnot(all(keep[focus]))
if(!all(keep)) {
  print(targets[!keep])
  targets = targets[keep]
  E = E[keep,,drop=FALSE]
  D = D[keep,,drop=FALSE]
  ix = match(key_of(q),key_of(targets))
  focus = ix[q$scan=="ixn" & q$bin=="line cross"]
}
rm(fits)
invisible(gc())
tr = read_fit("training_rows_supported_analyte_global_ldpruned")
pool = function(field) {
  v = lapply(tr$blocks,function(x) x[[field]][,studies,drop=FALSE])
  y = do.call(rbind,unname(v))
  rownames(y) = unlist(Map(function(g,m) paste(g,rownames(m),sep="::"),tr$prune_stats$gene,v),use.names=FALSE)
  y
}
B = pool("Bhat")
S = pool("Shat")
stopifnot(nrow(B)==166705L,!anyDuplicated(rownames(B)),identical(dimnames(B),dimnames(S)))
shared = match(rownames(E),rownames(B))
hit = which(!is.na(shared))
stopifnot(length(hit)>0, isTRUE(all.equal(unname(E[hit,]),unname(B[shared[hit],]),tolerance=1e-7)),
          isTRUE(all.equal(unname(D[hit,]),unname(S[shared[hit],]),tolerance=1e-7)))
missing = which(is.na(shared))
B = rbind(B,E[missing,,drop=FALSE])
S = rbind(S,D[missing,,drop=FALSE])
train = seq_len(166705L)
ev = match(rownames(E),rownames(B))
mask = is.finite(B)&is.finite(S)&S>0
B[!mask] = S[!mask] = NA_real_
stopifnot(min(rowSums(mask))>=2,all(is.finite(B[mask]/S[mask])))
cat("Studies per training association and per evaluation association\n")
print(table(rowSums(mask[train,])))
print(table(rowSums(mask[ev,])))

old = read_fit("global_mash_model")
oldV = read_fit("null_correlation")
cat("Archived training alpha and dimensions\n")
print(old$alpha)
stopifnot(old$alpha==1,nrow(old$vloglik)==166705L,all(oldV==diag(K)))
oldg = get_fitted_g(old)
rm(old)
invisible(gc())

historic = posterior(E,D,oldg,oldV,1)
n_old = score(historic)
print(table(q$bin,rowSums(is.finite(E)&is.finite(D))[ix]>=5,useNA="ifany"))
raw = data.table(gene=rep(targets$gene,K),marker=rep(targets$marker,K),
  focus=rep(seq_len(nrow(targets)) %in% focus,K),study=rep(studies,each=nrow(E)),
  product=rep(product,each=nrow(E)),beta=c(E),se=c(D))
raw[,archived_pm:=c(historic$pm)]
raw[,archived_lfsr:=c(historic$lfsr)]
raw[,archived_call:=rep(historic$call,K)]
raw[,MKT1:=marker %in% c("chrXIV:465005","chrXIV:465187","chrXIV:478701")]
stopifnot(uniqueN(raw[focus==TRUE & MKT1==TRUE,.(gene,marker)])==26L)
raw[,z:=beta/se]
raw[,direction:=sign(beta)]
raw[,nominal:=abs(z)>qnorm(.975)]
print(raw[focus==TRUE,.(measured=sum(is.finite(z)),nominal=sum(nominal,na.rm=TRUE)),by=study])
# Count each gene-marker once regardless of how many significant studies it has.
support = raw[focus==TRUE, {
  b = beta[product=="protein" & is.finite(beta)]
  r = beta[product=="mRNA" & is.finite(beta)]
  list(n_protein=length(b),positive_protein=sum(b>0),negative_protein=sum(b<0),
       n_rna=length(r),positive_rna=sum(r>0),negative_rna=sum(r<0),
       protein_unanimous=length(b)>=2 && length(unique(sign(b)))==1,
       all_opposite=all(b>0) && all(r<0) || all(b<0) && all(r>0))
},by=.(gene,marker)]
stopifnot(nrow(support)==37L)
print(support[,.(loci=.N,multiple_proteins=sum(n_protein>=2),unanimous=sum(protein_unanimous)),by=marker])
fwrite(support,"support.tsv",sep="\t")
fwrite(raw,"raw.tsv",sep="\t")
fwrite(raw[focus==TRUE],"focus.tsv",sep="\t")

if(n_old!=11L) stop("Archived reversal count differs from manuscript. Inspect focus.tsv before interpreting refits.")
# Estimate the error correlation among weak, jointly measured effects.
Z = B[train,]/S[train,]
maxz = function(z) {
  z[!is.finite(z)] = 0
  Reduce(pmax,as.data.frame(abs(z)))
}
weak = which(maxz(Z)<2)
stopifnot(length(weak)>200)
print(crossprod(is.finite(Z[weak,])))
V = check_v(cor(Z[weak,],use="pairwise.complete.obs"))
print(round(V,3))

anchor = match("AlbertAlt_2018",studies)
stopifnot(!is.na(anchor))
strong_rows = function(Y) train[maxz(Y[train,]/S[train,])>=3]
strong = strong_rows(B)
a = estimate_scale(B[strong,],S[strong,],V,anchor)$a
print(a)
for (cut in c(4,5,8)) {
  i = train[maxz(Z)>=cut]
  if(length(i)>=30 && min(colSums(mask[i,]))>=5) print(try(estimate_scale(B[i,],S[i,],V,anchor)$a))
}
pairs = rbindlist(combn(seq_len(K),2,function(j) {
  i = train[mask[train,j[1]] & mask[train,j[2]]]
  b = B[i,j]
  precise = rowSums(sweep(S[i,j],2,apply(S[i,j],2,median),"<="))==2
  data.table(left=studies[j[1]],right=studies[j[2]],n=length(i),
    raw_r=cor(b)[1,2],precise_n=sum(precise),precise_r=cor(b[precise,])[1,2],
    raw_slope_ratio=a[j[2]]/a[j[1]],error_r=V[j[1],j[2]])
},simplify=FALSE))
fwrite(pairs,"pairs.tsv",sep="\t")
fwrite(data.table(study=studies,scale=a,median_se=apply(S,2,median,na.rm=TRUE),V),"scale.tsv",sep="\t")

pdf("unshrunken.pdf",width=10,height=10)
par(mfrow=c(3,3),mar=c(3.5,3.5,1,1),mgp=c(1.9,.5,0),cex=.78)
for (i in seq_len(nrow(pairs))) {
  j = match(c(pairs$left[i],pairs$right[i]),studies)
  lim = max(abs(B[train,j]),na.rm=TRUE)
  smoothScatter(B[train,j[1]],B[train,j[2]],xlab=studies[j[1]],ylab=studies[j[2]],
    xlim=c(-lim,lim),ylim=c(-lim,lim),nrpoints=0)
  abline(0,1,lty=2)
  abline(0,a[j[2]]/a[j[1]],col="blue")
  points(E[focus,j[1]],E[focus,j[2]],pch=1,col="firebrick",cex=.65)
}
dev.off()

fit = function(Y,scale,validate=FALSE) {
  strong = strong_rows(Y)
  y = sweep(Y,2,scale,"/")
  s = sweep(S,2,scale,"/")
  stopifnot(max(abs(y[mask]/s[mask]-Y[mask]/S[mask]))<1e-8)
  d = mash_set_data(y[strong,],s[strong,],V=masked_v(mask[strong,],V),alpha=0)
  pc = cov_pca(d,npc=5)
  U = c(cov_canonical(d),pc,cov_ed(d,pc))
  g = estimate_prior(y[train,],s[train,],V,U,validate)
  stopifnot(abs(sum(g$pi)-1)<1e-6)
  z = posterior(y[ev,],s[ev,],g,V,0)
  list(post=z,g=g)
}

set.seed(20261218)
cat("Rescaled fit\n")
adjusted = fit(B,a,validate=TRUE)
score(adjusted$post)
set.seed(20261218)
cat("Unscaled effect-size control\n")
control = fit(B,rep(1,K))
score(control$post)
res = cbind(q,archived_EZ=historic$call[ix],
            unscaled=control$post$call[ix],scaled=adjusted$post$call[ix])
fwrite(res,"classes.tsv",sep="\t")
fwrite(res[scan=="ixn" & bin=="line cross"],"reversals.tsv",sep="\t")
raw[,adjusted_beta:=c(sweep(adjusted$post$pm,2,a,"*"))]
raw[,adjusted_lfsr:=c(adjusted$post$lfsr)]
fwrite(raw,"posterior.tsv",sep="\t")
saveRDS(list(control=control,adjusted=adjusted,V=V,a=a,targets=targets),"models.rds")

# Preserve a single draw per gene-marker even when a lead also trains the prior.
projection = project_scalar(B,S,mask,V,a)
groups = split(seq_len(nrow(B)),seq_len(nrow(B)) %in% unique(c(strong,ev)))
mixtures = lapply(groups,function(i) scalar_mixture(projection$theta[i],projection$se[i]))
peak = function() as.numeric(strsplit(trimws(grep("^VmHWM:",readLines("/proc/self/status"),value=TRUE))," +")[[1]][2])/1024
simulate = function(seed) {
  start = proc.time()[3]
  set.seed(20261218L+seed)
  amplitude = numeric(nrow(B))
  for(k in seq_along(groups)) {
    i = groups[[k]]
    amplitude[i] = draw_scalar(projection$theta[i],projection$se[i],mixtures[[k]])
  }
  noise = (matrix(rnorm(length(B)),ncol=K) %*% chol(V))*S
  Y = tcrossprod(amplitude,a)+noise
  ii = strong_rows(Y)
  sc = estimate_scale(Y[ii,],S[ii,],V,anchor)$a
  null = fit(Y,sc)
  # Conditional recovery at fixed standardized mRNA strengths with the same noise.
  # These counterfactuals score the fitted null prior without altering its training.
  m = product=="mRNA"
  orientation = ifelse(projection$theta[ev]<0,-1,1)
  ref = apply(sweep(S[ev,m],2,a[m],"/"),1,median,na.rm=TRUE)
  stopifnot(all(is.finite(ref)))
  trials = lapply(c(2,3,5),function(z) {
    truth = tcrossprod(z*ref*orientation,a*ifelse(m,1,-1))
    alt = posterior(sweep(truth+noise[ev,],2,sc,"/"),sweep(S[ev,],2,sc,"/"),null$g,V,0)
    recovered = alt$call=="discordant" & rowSums(alt$lfsr[,m]<.05 & sign(alt$pm[,m])==orientation,na.rm=TRUE)>0
    c(all=sum(recovered),focus=sum(recovered[focus]))
  })
  # Refit after injecting reversals into the 37 focal associations, including
  # their training rows where present. Keep the observed sampling errors fixed.
  flip = ev[focus]
  Y[flip,] = tcrossprod(3*ref[focus]*orientation[focus],a*ifelse(m,1,-1))+noise[flip,]
  ii = strong_rows(Y)
  sc_alt = estimate_scale(Y[ii,],S[ii,],V,anchor)$a
  alt = fit(Y,sc_alt)$post
  correct = alt$call=="discordant" & rowSums(alt$lfsr[,m]<.05 & sign(alt$pm[,m])==orientation,na.rm=TRUE)>0
  out = data.table(seed=seed,refit_focus3=sum(correct[focus]),training_overlap=sum(flip %in% train),total=length(ev),null_all=sum(null$post$call=="discordant"),
    null_focus=sum(null$post$call[focus]=="discordant"),
    recover2=trials[[1]][1],focus2=trials[[1]][2],recover3=trials[[2]][1],focus3=trials[[2]][2],
    recover5=trials[[3]][1],focus5=trials[[3]][2],seconds=unname(proc.time()[3]-start),peak_mib=peak())
  fwrite(out,sprintf("replicate_%02d.tsv",seed),sep="\t")
  out
}
invisible(gc())
pilot = simulate(1L)
print(pilot)
workers = min(8L,floor(100000/(1.6*pilot$peak_mib)))
stopifnot(workers>=1L)
cat("Workers",workers,"\n")
runs = parallel::mclapply(2:39,simulate,mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(runs,is.data.frame,logical(1))))
results = rbindlist(c(list(pilot),runs))
stopifnot(identical(sort(results$seed),1:39))
fwrite(results,"simulation.tsv",sep="\t")
print(summary(results))
cat("Completed all 39 conditional replicates\n")
