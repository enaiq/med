# R used by verify_validation.py, not intended to export subject rows.
a<-commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==4L)
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(survivalROC))
stopifnot(as.character(packageVersion("survivalROC"))=="1.0.3")
g<-read.delim(a[1],na.strings="NA")
v<-read.delim(a[2],na.strings="NA")
src<-readLines(a[3],warn=FALSE)
stopifnot(grepl("^cindex_boostrapping",src[2222]),
          grepl("replace = FALSE",src[2230]),
          grepl("coxph\\(formula,data=subset_sample_data\\)",src[2234]),
          grepl("^unicox<-",src[2355]))
eval(parse(text=src[2222:2239]))
eval(parse(text=src[2355:2370]))
outfile<-file(a[4],"wt")
emit<-function(k,v) writeLines(paste(k,paste(sprintf("%.10f",v),collapse="\t"),sep="\t"),outfile)
cohort<-function(x,t,e,scale=1){d<-data.frame(s=factor(x$Subtype),t=x[[t]]/scale,e=x[[e]]); d[complete.cases(d)&d$t>0,]}
geo<-cohort(g,"time","event")
tcga<-cohort(v,"OS.time","OS")
old<-cohort(v,"time_m","event_m")
coefby<-function(d){
 m<-coxph(Surv(t,e)~s,d)
 as.numeric(predict(m,data.frame(s=factor(1:4)),reference="zero"))
}
row_roc<-function(d,sc,by,method) {
  get<-function(t) survivalROC(Stime=d$t,status=d$e,marker=sc[as.integer(d$s)],predict.time=t,
                         method=method,span=.25*nrow(d)^(-.2))$AUC
  vapply(by*c(1,3,5,7),get,0)
}
cs<-coefby(geo)
cv<-coefby(tcga)
emit("GEO_cox_linear_predictor_by_group",cs)
emit("TCGA_cox_linear_predictor_by_group",cv)
emit("subtype_rank_1_training_lowest",order(cs))
emit("subtype_rank_1_validation_lowest",order(cv))
emit("training_fitted_NNE_GEO_day",row_roc(geo,cs,365,"NNE"))
emit("training_fitted_KM_GEO_day",row_roc(geo,cs,365,"KM"))
gx<-cohort(subset(g,exclude==0),"time","event")
gr<-cohort(g,"RFS.time","RFS")
emit("training_OS_excluding_submitting_label_cases",row_roc(gx,coefby(gx),365,"NNE"))
emit("training_RFS_external_endpoint_control",row_roc(gr,coefby(gr),365,"NNE"))
for (method in c("NNE","KM")) for (scale in c(1,30)) {
  u<-cohort(v,"OS.time","OS",scale)
  by<-if (scale==1)365 else 12
  for (s in c("frozen","refit")) {
    c0<-if(s=="frozen")cs else coefby(u)
    emit(paste("TCGA",method,scale,s,sep="_"),row_roc(u,c0,by,method))
  }
}
for (s in c("frozen","refit")) {
  u<-cohort(v,"time_m","event_m",30)
  c0<-if(s=="frozen")cs else coefby(u)
  emit(paste("TCGA_older_Xena_NNE_30",s,sep="_"),row_roc(u,c0,12,"NNE"))
}
for (key in c("PFI","DSS")){
  u<-cohort(v,paste0(key,".time"),key,30)
  emit(paste("TCGA_alternative_endpoint_refit",key,sep="_"),row_roc(u,coefby(u),12,"NNE"))
}
chk<-function(d) {
  z<-survdiff(Surv(t,e)~s,d)
  c(nrow(d),z$chisq,pchisq(z$chisq,3,lower.tail=FALSE))
}
emit("geo_logrank_and_n",chk(geo))
emit("tcga_logrank_and_n",chk(tcga))
emit("tcga_old_source_logrank_and_n",chk(old))

# Exact published C-index helper; prespecified synthetic scores deliberately rank many subjects in reverse.
score<-as.numeric(unlist(lapply(split(1:40,rep(1:8,each=5)),rev),use.names=FALSE))
stopifnot(length(score)==40)
d<-data.frame(t=1:40,e=rep(1,40),lp=score)
set.seed(171)
with_refit<-as.numeric(cindex_boostrapping(d,Surv(t,e)~lp,.8,15))
fixed<-concordance(Surv(t,e)~lp,data=d,reverse=T)$concordance
# Positive reference: independent risk with reversed order fixes the direction.
fixed_ref<-concordance(Surv(t,e)~I(-lp),data=d,reverse=T)$concordance
emit("synthetic_frozen_score_cindex",fixed)
emit("synthetic_opposite_direction_fixed_score_cindex",fixed_ref)
emit("same_evaluation_subset_refitted_cindex",with_refit)
set.seed(171)
frozen_same <- replicate(15, {
  dd <- d[sample(seq_len(nrow(d)),round(.8*nrow(d)),replace=FALSE),]
  concordance(Surv(t,e)~lp, data=dd,reverse=T)$concordance
})
stopifnot(max(abs(frozen_same+with_refit-1))<1e-10)
emit("same_evaluation_subset_frozen_cindex",frozen_same)
emit("mean_frozen_vs_refit_in_identical_15_subsets",c(mean(frozen_same),mean(with_refit)))

# Execute the part of the actual helper that chooses input units and evaluates a "1-year" ROC.
u<-new.env(parent=globalenv())
u$data<-data.frame(t=c(6,8,10,12,100,200,400,500),e=1,score=c(1,1,1,1,0,0,1,1))
u$bmtime<-"t";u$bmstatus<-"e";u$marker<-"score";u$method<-"KM";u$predyear<-"1-year"
invisible(eval(parse(text=src[4169:4186]),envir=u))
one<-u$sumROC[[1]]$AUC
proper<-survivalROC(Stime=u$data$t,status=u$data$e,marker=u$data$score,predict.time=365,method="KM")$AUC
emit("synthetic_day_followup_auto_1year_eval_day_and_auc",c(u$years[1],one,365,proper))

# Exact published univariate selection function as an outcome dependence test.
set.seed(118)
XX<-as.data.frame(matrix(rnorm(240*160),nrow=240,ncol=160))
ended<-rexp(160)
et<-as.integer(runif(160)>.35)
tr<-1:136
te<-137:160
j<-c(te[-1],te[1])
newtime<-ended;newtime[te]<-ended[j]
newevent<-et;newevent[te]<-et[j]
pick<-function(t,e,x) order(unicox(t,e,x)[,"PValue"])[1:60]
whole<-pick(ended,et,XX);whole2<-pick(newtime,newevent,XX)
train<-pick(ended[tr],et[tr],XX[,tr]);train2<-pick(newtime[tr],newevent[tr],XX[,tr])
emit("synthetic_unchanged_screened_genes_after_perturbing_only_holdout_labels",
     c(length(intersect(whole,whole2)),length(intersect(train,train2)),60))
close(outfile)
