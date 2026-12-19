# Bai ESCC. Do not provide any patient records; only the published synthetic CSV is read.
# Run: Rscript verify_imputation.R /path/to/escc.zip
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 1L)
zip <- a[[1]]
files <- unzip(zip,list=TRUE)$Name
find <- function(n) {
  k <- files[basename(files)==n]
  stopifnot(length(k)==1L)
  k
}
src <- readLines(unz(zip,find("01_data_preprocessing.R")),warn=FALSE)
raw <- read.csv(unz(zip,find("Example_Data.csv")),na.strings=c("NA",""))
stopifnot(nrow(raw)==307L, all(c("rfstime","status") %in% names(raw)))
stopifnot(as.character(packageVersion("missForest"))=="1.5")
stopifnot(trimws(src[29]) ==
  "impute_res <- missForest(raw_data, ntree = 100, maxiter = 10, variablewise = TRUE, verbose = FALSE)")
suppressPackageStartupMessages(library(missForest))
ns <- list2env(list(raw_data=raw),parent=.GlobalEnv)
eval(parse(text=src[c(14,19,20,21)]),envir=ns)
data0 <- ns$raw_data
mask <- is.na(data0$Tumor_length)
# Fixed row partition independent of death/time and kept fixed under perturbation.
hold <- seq.int(3L,nrow(data0),by=3L)
train <- setdiff(seq_len(nrow(data0)),hold)
rot <- c(hold[-1],hold[1])
clock <- data0
clock$rfstime[hold] <- clock$rfstime[rot]
status <- data0
status$status[hold] <- status$status[rot]
both <- data0
both$rfstime[hold] <- clock$rfstime[hold]
both$status[hold] <- status$status[hold]
one <- data0
i0 <- intersect(which(mask),hold)[1]
one$rfstime[i0] <- max(one$rfstime) + 0.5
one$status[i0] <- if (as.character(one$status[i0])=="0") "1" else "0"
stopifnot(identical(data0[train,],both[train,]),
          identical(data0[,setdiff(names(data0),c("status","rfstime"))],
                    both[,setdiff(names(both),c("status","rfstime"))]))
replay <- function(df) {
  x <- list2env(list(raw_data=df),parent=.GlobalEnv)
  eval(parse(text=src[c(27,29,30)]),envir=x)
  x$complete_data$Tumor_length
}
res <- replay(data0)
no <- setdiff(names(data0),c("status","rfstime"))
fixed0 <- replay(data0[,no])
fixed1 <- replay(both[,no])
stopifnot(identical(fixed0,fixed1))
cat("kind\trows\tchanged\tmax_abs_difference\tmean_abs_difference\n")
print_acc <- function(label,i,u,v) {
  h <- abs(u[i]-v[i])
  cat(paste(label,length(i),sum(h>1e-10),format(max(h),digits=12),
      format(mean(h),digits=12),sep="\t"),"\n",sep="")
}
cat(paste("author_provided_synthetic_rows",nrow(data0),sum(mask),as.character(getRversion()),
          as.character(packageVersion("randomForest")),sep="\t"),"\n",sep="")
for (prefix in c("clock","status","both")) {
  out <- replay(get(prefix))
  print_acc(paste0(prefix,"_heldout_missing"),intersect(hold,which(mask)),res,out)
  print_acc(paste0(prefix,"_training_missing"),intersect(train,which(mask)),res,out)
  print_acc(paste0(prefix,"_observed_control"),which(!mask),res,out)
}
print_acc("omit_outcomes_all_missing_control",which(mask),fixed0,fixed1)
univariate <- data.frame(Tumor_length=c(rep(2,36L),rep(12,36L),NA_real_),
                        rfstime=c(rep(3,36L),rep(30,36L),3),
                        status=as.factor(c(rep(0,36L),rep(1,36L),0)))
uni_alt <- univariate
uni_alt[73L,c("rfstime","status")] <- uni_alt[72L,c("rfstime","status")]
print_acc("constructed_extreme_own_future",73L,replay(univariate),replay(uni_alt))
cat(paste("public_single_heldout_missing_row_clock_and_status",
          1L,as.integer(abs(res[i0]-replay(one)[i0])>1e-10),
          format(abs(res[i0]-replay(one)[i0]),digits=12),"-",sep="\t"),"\n",sep="")
