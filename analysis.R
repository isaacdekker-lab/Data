#!/usr/bin/env Rscript

if (sys.nframe()==0L) {
  arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  if(!length(arg))stop("Run with Rscript or source this file.")
  file <- sub("^--file=","",arg[1L])
  if(!file.exists(file))file <- gsub("~+~"," ",file,fixed=TRUE)
  envir <- new.env(parent=globalenv())
  sys.source(file,envir=envir,keep.source=FALSE)
  envir$focus_cli(commandArgs(TRUE))
  quit(save="no",status=0L)
}

# ============================================================================
# Model roster, plot style and ratio checks
# ============================================================================
# The archive is the candidate pool. No model is excluded before its ratios
# have been screened. Run state is reset before every complete analysis.
GOAT_ANALYSIS_VERSION <- "REGULARIZED TAU 2026-12-13-r35-AUDITED-2000"
GOAT_RATIO_COVARIANCE_POLICY <- "admissible_triplets_only_nonnegative_bounds_v2"
# Fixed number of requested replicates in every production bootstrap and
# Hosking--Wallis Monte Carlo test. The point estimate is an additional row.
GOAT_RESAMPLES <- 2000L
goat_production_resamples <- function(value=NULL, label="simulation count") {
  if(is.null(value)) return(GOAT_RESAMPLES)
  n <- suppressWarnings(as.numeric(value))
  if(length(n)!=1L || !is.finite(n) || n!=GOAT_RESAMPLES)
    stop(label, " must be ", GOAT_RESAMPLES, " for this analysis revision.", call.=FALSE)
  GOAT_RESAMPLES
}
goat_archive_models <- function() c("CNRM-ESM2-1","FGOALS-g3","IPSL-CM6A-LR",
  "MIROC-ES2L","MPI-ESM1-2-HR","MRI-ESM2-0","NorESM2-LM","TaiESM1","UKESM1-0-LL")
goat_roster_state <- new.env(parent=emptyenv())
goat_roster_state$models <- goat_archive_models()
goat_roster_state$screened <- FALSE
goat_main_models <- function() goat_roster_state$models
goat_excluded_models <- function() setdiff(goat_archive_models(),goat_main_models())
goat_set_main_models <- function(models) {
  models<-as.character(models)
  if(!length(models) || anyNA(models) || anyDuplicated(models) ||
     !all(models%in%goat_archive_models()))stop("Invalid automatically retained model roster.")
  goat_roster_state$models<-goat_archive_models()[goat_archive_models()%in%models]
  goat_roster_state$screened<-TRUE
  focus_trace_palette <<- focus_archive_palette[goat_main_models()]
  invisible(goat_main_models())
}
goat_reset_model_selection <- function() {
  goat_roster_state$models<-goat_archive_models()
  goat_roster_state$screened<-FALSE
  focus_trace_palette <<- focus_archive_palette[goat_archive_models()]
  invisible(goat_main_models())
}
goat_keep_main_rows <- function(d) {
  if(!"Model" %in% names(d))stop("Model identity is required before ensemble filtering.")
  d[is.na(d$Model) | !(as.character(d$Model) %in% goat_excluded_models()),,drop=FALSE]
}
goat_assert_members <- function(d,expected=goat_main_models()) {
  stopifnot(all(c("Model","Scenario") %in% names(d)))
  keys<-unique(d[c("Model","Scenario")])
  if(!setequal(as.character(keys$Model),expected) ||
     !setequal(as.character(keys$Scenario),c("ssp245","ssp585")) ||
     nrow(keys)!=2L*length(expected) || anyDuplicated(keys) ||
     any(table(factor(keys$Model,levels=expected),
               factor(keys$Scenario,levels=c("ssp245","ssp585")))!=1L))
    stop("Unexpected model/scenario roster; expected ",length(expected),
         " candidate or retained models under both SSPs, as specified for this stage.")
  invisible(TRUE)
}

# Classic journal typography, matched to the embedded LMRoman10-Regular/Bold
# fonts in 04c_QDM_3D_individual_GCMs.pdf. No font files are bundled/downloaded.
# Install the Latin Modern Roman fonts locally for an exact match; set
# GOAT_PAPER_FONT to the installed family name if auto-detection misses it.
# The satellite map retains its original device and geographic plot geometry.
paper_font <- local({
  chosen <- NULL
  function(device = TRUE) {
    # Base pdf() only accepts registered PDF families. The fallback device uses
    # Times, so the generic serif alias is appropriate there.
    if (device && identical(names(grDevices::dev.cur()), "pdf")) return("serif")
    if (!is.null(chosen)) return(chosen)
    preferred <- Sys.getenv("GOAT_PAPER_FONT", unset="")
    if (nzchar(preferred)) {
      chosen <<- preferred
      message("Manuscript figure font (override): ", chosen)
      return(chosen)
    }
    fonts <- character()
    fc <- Sys.which("fc-list")
    if (nzchar(fc)) {
      listed <- tryCatch(system2(fc, c(":", "family"), stdout=TRUE, stderr=FALSE),
                         error=function(e) character())
      fonts <- c(fonts, trimws(unlist(strsplit(listed, ",", fixed=TRUE))))
    }
    if (requireNamespace("systemfonts", quietly=TRUE)) {
      fonts <- c(fonts, tryCatch(as.character(systemfonts::system_fonts()$family),
                                error=function(e) character()))
    }
    fonts <- unique(fonts[!is.na(fonts) & nzchar(fonts)])
    # Fontconfig/TeX Type 1, macOS OpenType and other local naming conventions.
    candidates <- c("LMRoman10", "Latin Modern Roman 10", "LM Roman 10",
                    "Latin Modern Roman", "CMU Serif", "Computer Modern Roman",
                    "Computer Modern", "New Computer Modern", "Times New Roman")
    hit <- match(tolower(candidates), tolower(fonts))
    hit <- hit[!is.na(hit)]
    chosen <<- if (length(hit)) fonts[hit[1L]] else "serif"
    if (!tolower(chosen) %in% tolower(candidates[1:4]))
      warning("Latin Modern Roman 10 not detected; using ", chosen,
              ". Install Latin Modern or set GOAT_PAPER_FONT for an exact match.", call.=FALSE)
    message("Manuscript figure font: ", chosen)
    chosen
  }
})
# Use Cairo to embed the chosen text font in every non-map PDF. Keep the
# existing page dimensions, point sizes and multipage behavior at call sites.
paper_pdf <- function(file, width, height, pointsize=12, onefile=TRUE, bg="white") {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(file, width=width, height=height, pointsize=pointsize,
                        onefile=onefile, family=paper_font(FALSE), bg=bg)
  } else {
    warning("Cairo unavailable: PDF uses Times instead of Latin Modern Roman 10.", call.=FALSE)
    grDevices::pdf(file, width=width, height=height, pointsize=pointsize,
                   onefile=onefile, family="Times", useDingbats=FALSE, bg=bg)
  }
  graphics::par(family=paper_font())
  invisible(grDevices::dev.cur())
}
# Match PNG typography to the PDF. All grid text keeps its explicit fontfamily.
paper_png <- function(filename, ..., type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"), bg="white") {
  grDevices::png(filename, ..., type=type, bg=bg)
  graphics::par(family=paper_font())
  invisible(grDevices::dev.cur())
}
paper_model_lty <- c("solid","dashed","dotted","dotdash","longdash","twodash","13","31","73")
paper_family_lty <- c(GEV=1L,GNO=2L,GPA=3L,GLO=4L,PE3=5L)
paper_year_palette <- function(n) {
  grDevices::colorRampPalette(c("#344A77", "#567D9C", "#709B8B", "#B2A05D", "#B56A43", "#8B3D39"))(n)
}
paper_score_palette <- grDevices::colorRampPalette(c("#F5F2EA", "#C5D1DA", "#7C9CB6", "#355E85", "#233F62"))(7L)
paper_export <- function(draw,pdf,png=NULL,width,height) {
  if(!is.null(pdf)) {
    paper_pdf(pdf,width=width,height=height,pointsize=10)
    tryCatch(draw(),finally=grDevices::dev.off())
  }
  if(!is.null(png)) {
    paper_png(png,width=width,height=height,units="in",res=200,pointsize=10,
                   type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
    tryCatch(draw(),finally=grDevices::dev.off())
  }
  invisible(pdf)
}

# Ratio-space checks only: no restrictions on a fitted family's flow support,
# variance, or unrestricted theoretical Mahalanobis minimization.
# All climate predictors now use nonnegative precipitation or absolute temperature.
# Sample estimates can fall outside population ratio bounds: retain their raw
# values for diagnostics.
lm_ratio_issue <- function(x) {
  x <- as.numeric(x)
  if(length(x)!=3L || any(!is.finite(x))) return("Undefined L-moment ratio")
  issues <- character()
  if(x[1]<=0 || x[1]>=1) issues <- c(issues,"L-CV outside (0,1)")
  if(abs(x[2])>=1) issues <- c(issues,"L-skewness outside (-1,1)")
  if(x[2]<2*x[1]-1-1e-12) issues <- c(issues,"L-skewness below nonnegative L-CV bound")
  if(x[3]>=1) issues <- c(issues,"L-kurtosis >= 1")
  if(x[3]<(5*x[2]^2-1)/4-1e-12) issues <- c(issues,"L-kurtosis below L-skewness bound")
  paste(issues,collapse="; ")
}
lm_ratio_audit <- function(d, cols=c("LCV","Lskewness","Lkurtosis")) {
  stopifnot(all(cols %in% names(d)))
  d$LMRatioIssue <- vapply(seq_len(nrow(d)),function(i)
    lm_ratio_issue(unlist(d[i,cols,drop=FALSE],use.names=FALSE)),character(1L))
  d$ValidLMRatios <- !nzchar(d$LMRatioIssue)
  d
}
# ============================================================================
# Shared L-moment geometry and covariance
# ============================================================================
goat <- new.env(parent=globalenv())
goat$lm_ratio_issue <- lm_ratio_issue
evalq({
ms_rscript_folder <- function() {
  files <- unlist(lapply(sys.frames(),function(x) if(!is.null(x$ofile)) as.character(x$ofile)),use.names=FALSE)
  args <- commandArgs(FALSE)
  cmdfile <- sub("^--file=","",grep("^--file=",args,value=TRUE))
  actual <- c(files,cmdfile)
  spaced <- !file.exists(actual)
  actual[spaced] <- gsub("~+~"," ",actual[spaced],fixed=TRUE)
  actual <- actual[file.exists(actual)]
  if (length(actual)) dirname(normalizePath(tail(actual,1L))) else getwd()
}

fit_family <- function(L, family) {
  if (!family %in% names(FIT_FUNCTIONS))
    stop("Unknown distribution family: ", family, call. = FALSE)
  estimator <- getExportedValue("lmomco", FIT_FUNCTIONS[[family]])
  L <- as.numeric(L[c("L1", "L2", "L3")])
  if (length(L) != 3L || any(!is.finite(L)) || L[2L] <= 0 ||
      abs(L[3L] / L[2L]) >= 1) return(NULL)
  # vec2lmom expects (L1, L2, tau3): NOT (L1,L2,L3).
  # Using 3 entries deliberately: only 3 L-moments fit these 3-p families.
  obj <- tryCatch(lmomco::vec2lmom(c(L[1L], L[2L], L[3L] / L[2L]),
                                    checklmom = TRUE), error = function(e) NULL)
  if (is.null(obj)) return(NULL)
  p <- suppressWarnings(tryCatch(estimator(obj), error = function(e) NULL))
  if (is.null(p) || is.null(p$para) || length(p$para) != 3L ||
      any(!is.finite(p$para)) || p$para[2L] <= 0) return(NULL)
  p
}

FIT_FUNCTIONS <- structure(c("pargev", "parglo", "pargno", "parpe3", "pargpa"), names = c("GEV", "GLO", "GNO", "PE3", 
"GPA"))

# Entire signed L-skewness domain, apart from degenerate endpoints +/-1.
# Only lmomco estimability and finite theoretical L-moment ratios are
# required. No flow-support, variance, L-CV, or quantile-based family filters.
ms_family_nodes <- function(step=.001) {
  stopifnot(length(step)==1L,is.finite(step),step>0,step<1)
  target <- sort(unique(c(seq(-1+1e-7,1-1e-7,
    length.out=ceiling((2-2e-7)/step)+1L),0)))
  make <- function(f) {
    at <- function(t3) {
      p <- fit_family(c(L1=10,L2=1,L3=t3),f)
      if(is.null(p)) return(c(NA_real_,NA_real_))
      m <- suppressWarnings(tryCatch(lmomco::par2lmom(p),error=function(e) NULL))
      if(is.null(m)||length(m$ratios)<4L) return(c(NA_real_,NA_real_))
      as.numeric(m$ratios[3:4])
    }
    v <- t(vapply(target,at,numeric(2L)))
    colnames(v) <- c("t3","t4")
    v <- unique(v[apply(v,1L,function(x)all(is.finite(x))),,drop=FALSE])
    if(!nrow(v)) stop("No estimable theoretical L-moment nodes for ",f)
    list(v=v[order(v[,"t3"]),,drop=FALSE])
  }
  stats::setNames(lapply(names(FIT_FUNCTIONS),make),names(FIT_FUNCTIONS))
}

# Profile analytically over the unrestricted L-CV coordinate. At each node
# u*=b^T C^-1 v, so the 3D quadratic form equals the marginal 2D form.
# Do not use the lower-right block of the inverse of the 3D covariance.
# The nominal 3D joint ellipsoid still uses the full covariance.
ms_unrestricted_profile <- function(mu,S,nodes) {
  stopifnot(length(mu)==3L,all(is.finite(mu)),all(dim(S)==c(3L,3L)))
  P <- chol2inv(chol(S))
  K <- chol2inv(chol(S[2:3,2:3]))
  slope <- as.numeric(K%*%S[2:3,1])
  lapply(nodes,function(node) {
    v <- sweep(node$v,2L,mu[2:3],"-")
    d2 <- rowSums((v%*%K)*v)
    j <- which.min(d2)
    point <- c(mu[1]+sum(v[j,]*slope),node$v[j,])
    residual <- point-mu
    direct <- as.numeric(crossprod(residual,P%*%residual))
    stopifnot(abs(direct-d2[j])<=1e-8*max(1,abs(direct)))
    list(D=sqrt(max(0,d2[j])),point=unname(point))
  })
}

goat_lmr_exact_cov <- function(x) {
  x <- sort(as.numeric(x))
  z <- goat_lmr_count_kernel(length(x))
  G <- kronecker(matrix(diff(x),ncol=1L),diag(4L))
  C <- crossprod(G,z$cov%*%G)
  (C+t(C))/2
}

# Wang and Hutson (2013), section 3.1, equations 18, 20 and 21.
# Joint empirical bootstrap rank counts evaluate the exact L-moment covariance
# in eq. 18. The sample ratio Jacobian implements eq. 20 and adds L2/L1.
# The centred quadratic form in eq. 21 then uses three degrees of freedom
# for the joint region of L-CV, L-skewness and L-kurtosis.
# Coverage is approximate at small n (Wang and Hutson, 2013); Jaccard and
# family compatibility are descriptive, not tests or parent-family identification.
goat_lmr_count_kernel <- local({
  cache <- new.env(parent=emptyenv())
  function(n) {
    key <- as.character(n)
    if (exists(key,cache,inherits=FALSE)) return(cache[[key]])
    if(n<4L) stop('At least four observations required')
    counts <- 0:n
    cuts <- seq_len(n-1L)
    pwm <- vapply(0:3,function(k) choose(seq_len(n)-1L,k)/(n*choose(n-1L,k)),numeric(n))
    w <- cbind(pwm[,1L], 2*pwm[,2L]-pwm[,1L],
      6*pwm[,3L]-6*pwm[,2L]+pwm[,1L],
      20*pwm[,4L]-30*pwm[,3L]+12*pwm[,2L]-pwm[,1L])
    cum <- rbind(rep(0,4L),apply(w,2L,cumsum))
    mass <- vapply(cuts,function(j) stats::dbinom(counts,n,j/n),numeric(n+1L))
    centered <- lapply(cuts,function(j) sweep(cum,2L,drop(crossprod(mass[,j],cum)),'-'))
    # N_j counts the bootstrap sample values at/below ordered rank j.
    # N_k ~ Bin(n,k/n), N_j | N_k=b ~ Bin(b,j/k) for j<k.
    # Any bootstrap L-statistic is a constant minus the observed spacings
    # times cumulative weights evaluated at the corresponding counts.
    C <- matrix(0,4L*(n-1L),4L*(n-1L))
    for(k in cuts) {
      kk <- 4L*(k-1L)+1:4
      wk <- mass[,k]*centered[[k]]
      C[kk,kk] <- crossprod(centered[[k]],wk)
      for(j in seq_len(k-1L)) {
        jj <- 4L*(j-1L)+1:4
        cond <- outer(counts,counts,function(a,b) stats::dbinom(a,b,j/k))
        block <- crossprod(centered[[j]],cond%*%wk)
        C[jj,kk] <- block
        C[kk,jj] <- t(block)
      }
    }
    cache[[key]] <- list(cov=C,weights=w)
    cache[[key]]
  }
})

ms_shape_stats <- function(x) {
  if (length(x)<4L || any(!is.finite(x)) || any(x<0) || diff(range(x))<=0)
    stop("Joint L-moment ratios require at least four finite, nonconstant, nonnegative values.")
  x <- sort(x)
  kernel <- goat_lmr_count_kernel(length(x))
  L <- drop(crossprod(kernel$weights,x))
  if (L[1]<=0 || L[2]<=0) stop("Undefined L-moment denominator")
  tau <- c(tau2=L[2]/L[1],tau3=L[3]/L[2],tau4=L[4]/L[2])
  J <- rbind(c(-tau[1]/L[1],1/L[1],0,0), c(0,-tau[2]/L[2],1/L[2],0),
             c(0,-tau[3]/L[2],0,1/L[2]))
  C <- goat_lmr_exact_cov(x)
  S <- J %*% C %*% t(J)
  S <- (S+t(S))/2
  if (inherits(try(chol(S),silent=TRUE),"try-error")) stop("Singular joint covariance")
  list(L=unname(L),tau=tau,S=S,LMRatioIssue=lm_ratio_issue(tau),
       ValidLMRatios=!nzchar(lm_ratio_issue(tau)))
}

}, envir=goat)
# ============================================================================
# Historical comparison data and uncertainty regions
# ============================================================================
historical <- new.env(parent=globalenv())
historical$lm_ratio_issue <- lm_ratio_issue
# Both analysis environments use the same deterministic covariance kernel.
historical$goat_lmr_count_kernel <- goat$goat_lmr_count_kernel
historical$goat_lmr_exact_cov <- goat$goat_lmr_exact_cov
evalq({
ratio_surface_styles <- function() {
  data.frame(Family=c("GEV","GNO","GPA","GLO","PE3"),
    Label=c("Generalized extreme value","Generalized normal","Generalized Pareto",
            "Generalized logistic","Pearson type III"),
    Colour=c("#875A42","#5C5686","#9C6C27","#346A80","#55714A"),
    ParameterName=c("Hosking GEV kappa","Hosking GNO kappa","Hosking GPA kappa",
                    "Hosking GLO kappa","Pearson III conventional skewness"),
    stringsAsFactors=FALSE)
}

ratio_surface_loci <- function(n_shape=181L) {
  if(!is.numeric(n_shape) || length(n_shape)!=1L || !is.finite(n_shape) ||
     n_shape!=as.integer(n_shape) || n_shape<8L)
    stop("n_shape must be an integer of at least eight.")
  if(!requireNamespace("lmomco",quietly=TRUE))
    stop("Install the R package lmomco to compute population L-moments.")
  style <- ratio_surface_styles()
  family <- function(f,p,s,k,max_cv) {
    info <- style[style$Family==f,]
    d <- data.frame(Family=f,Label=info$Label,ParameterName=info$ParameterName,
      Parameter=p,Lskew=s,Lkurt=k,MaxNonnegativeLCV=max_cv,stringsAsFactors=FALSE)
    d <- d[order(d$Lskew),,drop=FALSE]
    d$ShapeIndex <- seq_len(nrow(d))
    d
  }
  normal_kurt <- 30*atan(sqrt(2))/pi - 9
  # Broad, finite parameter domain. Endpoints at tau3=+/-1 are degenerate or
  # non-finite-mean limits. Include the exact symmetric section of every locus.
  target <- sort(unique(c(round(seq(-.9998,.9998,length.out=n_shape),12),0)))
  # GEV uses Hosking's sign. kappa<0 means Frechet, kappa=0 means Gumbel,
  # and kappa>0 is reverse Weibull (upper bounded, lower unbounded).
  gev_skew <- function(k) {
    if(k==0) return(2*log(3)/log(2)-3)
    2*expm1(-k*log(3))/expm1(-k*log(2))-3
  }
  k <- vapply(target,function(s) stats::uniroot(function(k) gev_skew(k)-s,
                  c(-.9999999,22),tol=1e-13)$root,numeric(1))
  k <- sort(unique(c(k,0)))
  s <- vapply(k,gev_skew,numeric(1))
  # At kappa=0 use the analytic Gumbel limit instead of 0/0.
  d2 <- expm1(-k*log(2)); d3 <- expm1(-k*log(3)); d4 <- expm1(-k*log(4))
  kurt <- rep((5*log(4)-10*log(3)+6*log(2))/log(2),length(k))
  nz <- k!=0
  kurt[nz] <- (5*d4[nz]-10*d3[nz]+6*d2[nz])/d2[nz]
  gev <- family("GEV",k,s,kurt,ifelse(k<0,d2,NA_real_))

  s <- target
  glo <- family("GLO",-s,s,(1+5*s^2)/6,ifelse(s>0,s,NA_real_))
  # GPA with threshold zero has maximum tau2=1/(2+k); every shape has a
  # finite lower endpoint. Exact standard shifted uniform and exponential
  # shape parameters are included.
  s <- sort(unique(c(target,1/3)))
  k <- (1-3*s)/(1+s)
  gpa <- family("GPA",k,s,s*(2-k)/(4+k),1/(2+k))

  # The positive-skew GNO branch is a shifted lognormal. The PE3 branch is a
  # shifted gamma. Reflection reverses tau3 and preserves tau4, while moving
  # the finite lower endpoint to an upper endpoint. Parameter interpolation
  # is used only to distribute sample shapes over tau3; the plotted coordinates
  # are evaluated afresh at those parameters.
  positive_target <- sort(unique(abs(target[target!=0])))
  pr <- function(a) vapply(a,function(x)
    unname(lmomco::lmomgam(lmomco::vec2par(c(x,1),"gam"))$ratios[2:4]),numeric(3L))
  lr <- function(sigma) vapply(sigma,function(x)
    unname(lmomco::lmomln3(lmomco::vec2par(c(0,0,x),"ln3"))$ratios[2:4]),numeric(3L))
  select_parameters <- function(p,ratios,extra) {
    proposed <- stats::approx(c(0,ratios[2,]),c(0,p),positive_target,rule=2)$y
    sort(unique(c(proposed[proposed>0],extra)))
  }

  sigma_lookup <- seq(.002,6.5,length.out=301L)
  sig <- select_parameters(sigma_lookup,lr(sigma_lookup),1)
  lognorm <- lr(sig)
  gno <- family("GNO",c(sig,0,-sig),c(-lognorm[2,],0,lognorm[2,]),
    c(lognorm[3,],normal_kurt,lognorm[3,]),
    c(rep(NA_real_,length(sig)),NA_real_,lognorm[1,]))

  # Gamma's shape a maps to the Pearson conventional skewness g=2/sqrt(a).
  g_lookup <- exp(seq(log(.002),log(360),length.out=401L))
  g <- select_parameters(g_lookup,pr(4/g_lookup^2),2)
  gam <- pr(4/g^2)
  gam[,g==2] <- c(.5,1/3,1/6)
  pe3 <- family("PE3",c(-g,0,g),c(-gam[2,],0,gam[2,]),
    c(gam[3,],normal_kurt,gam[3,]),
    c(rep(NA_real_,length(g)),NA_real_,gam[1,]))
  d <- rbind(gev,gno,gpa,glo,pe3)
  rownames(d) <- NULL
  d
}

full3d_theory_surfaces <- function(lcv=seq(.005,1,length.out=25L),n_shape=181L) {
  if(!is.numeric(lcv) || length(lcv)<2L || any(!is.finite(lcv)) || any(lcv<=0))
    stop("lcv must contain at least two distinct, positive, finite coordinates.")
  lcv <- sort(unique(lcv))
  if(length(lcv)<2L) stop("lcv must contain at least two distinct coordinates.")
  loci <- ratio_surface_loci(n_shape=n_shape)
  vertices <- loci[rep(seq_len(nrow(loci)),each=length(lcv)),,drop=FALSE]
  vertices$CVIndex <- rep(seq_along(lcv),nrow(loci))
  vertices$LCV <- lcv[vertices$CVIndex]
  tol <- 32*.Machine$double.eps
  vertices$NonnegativeSupport <- is.finite(vertices$MaxNonnegativeLCV) &
                                vertices$LCV<=vertices$MaxNonnegativeLCV+tol
  vars <- c("Family","Label","ShapeIndex","CVIndex","ParameterName","Parameter",
            "Lskew","LCV","Lkurt","MaxNonnegativeLCV","NonnegativeSupport")
  vertices <- vertices[,vars]
  rownames(vertices) <- NULL
  vertices
}

ms_ratio_admissible <- function(x) !nzchar(lm_ratio_issue(x))

ms_hist_regional_overlap <- function(observed, other, directions) {
  # x = center + sqrt(chi-squared cutoff) * transform * u, for ||u|| <= 1.
  # Start in the observed unit sphere and clip each outward ray to both regions.
  levels <- c(0.50, 0.95)
  radius <- sqrt(stats::qchisq(levels, df = 3L))
  common <- (4 * pi / 3) * radius^3
  obs_volume <- common * prod(diag(observed$transform))
  other_volume <- common * prod(diag(other$transform))
  if (identical(observed$center, other$center) &&
      identical(observed$transform, other$transform)) {
    intersection <- obs_volume
  } else {
    map <- forwardsolve(other$transform, observed$transform)
    w <- directions %*% t(map)
    a <- rowSums(w^2)
    displacement <- forwardsolve(other$transform, observed$center - other$center)
    proj <- drop(w %*% displacement)
    fraction <- vapply(radius, function(r) {
      b <- proj / r
      constant <- sum((displacement / r)^2) - 1
      discriminant <- b^2 - a * constant
      half <- sqrt(pmax(0, discriminant))
      low <- pmax(0, (-b - half) / a)
      high <- pmin(1, (-b + half) / a)
      mean(ifelse(discriminant > 0 & high > low, high^3 - low^3, 0))
    }, numeric(1))
    intersection <- pmin(obs_volume * fraction, obs_volume, other_volume)
  }
  union_volume <- obs_volume + other_volume - intersection
  list(jaccard = 100 * (intersection / union_volume),
       observed_volume = obs_volume, other_volume = other_volume,
       intersection = intersection, union = union_volume)
}

ms_hist_regional_directions <- function() {
  nz <- 512L
  nphi <- 2L * nz
  z <- rep(-1 + (seq_len(nz) - 0.5) * 2 / nz, each = nphi)
  phi <- rep((seq_len(nphi) - 0.5) * 2 * pi / nphi, times = nz)
  radius <- sqrt(1 - z^2)
  cbind(radius * cos(phi), radius * sin(phi), z)
}

ms_ratio_region <- function(center,cov) {
  if(any(!is.finite(center)) || any(!is.finite(cov)))return(NULL)
  root <- tryCatch(unname(t(chol(cov))),error=function(e) NULL)
  if(is.null(root))return(NULL)
  list(center=unname(center),transform=root)
}

ms_hist_scan_Q_cov <- function(q) {
    L <- as.numeric(lmomco::lmoms(q, nmom = 4)$lambdas)
    C <- goat_lmr_exact_cov(q)
    J <- matrix(c(-L[2]/L[1]^2, 1/L[1], 0, 0, 0, -L[3]/L[2]^2, 1/L[2], 0, 0, -L[4]/L[2]^2, 0, 1/L[2]), 
        3, byrow = TRUE)
    S <- J %*% C %*% t(J)
    dimnames(S) <- list(paste0("tau", 2:4), paste0("tau", 2:4))
    chol(S)
    S
}

ms_hist_scan_ratio <- function(x) {
    if (length(x) < 5L || any(!is.finite(x)) || diff(range(x)) == 0) 
        return(rep(NA_real_, 3L))
    L <- as.numeric(lmomco::lmoms(x, nmom = 4L)$lambdas)
    if (!all(is.finite(L)) || L[2] <= 0 || abs(L[1]) <= 64 * .Machine$double.eps * max(1, max(abs(x)))) 
        return(rep(NA_real_, 3L))
    c(L[2]/L[1], L[3]/L[2], L[4]/L[2])
}

ms_ratio_moments <- function(x) {
  center <- ms_hist_scan_ratio(x)
  S <- if(all(is.finite(center))) tryCatch(ms_hist_scan_Q_cov(x),
       error=function(e) matrix(NA_real_,3L,3L)) else matrix(NA_real_,3L,3L)
  list(center=center,cov=S)
}

reviewer_regions_from_annual <- function(annual, years) {
  needed <- c("Year","Series","Model","Scenario","Realization","Value")
  stopifnot(all(needed %in% names(annual)), !anyDuplicated(annual[c("Year","Series")]),
            !anyNA(annual$Year), !anyNA(annual$Series))
  years <- sort(unique(as.integer(years)))
  if(length(years)<5L || anyNA(years)) stop("Insufficient shared seasons.")
  ids <- unique(as.character(annual$Series))
  if(!"Observed" %in% ids) stop('The measured reference must have Series="Observed".')
  ids <- c("Observed",setdiff(ids,"Observed"))
  annual <- annual[annual$Year %in% years,,drop=FALSE]
  parts <- lapply(ids,function(id) {
    x <- annual[annual$Series==id,,drop=FALSE]
    if(!identical(sort(as.integer(x$Year)), years) || !all(is.finite(x$Value)))
      stop("Incomplete common-year comparison for ",id)
    if(nrow(unique(x[c("Model","Scenario","Realization")]))!=1L)
      stop("Conflicting model/realization identity for ",id)
    x[match(years,x$Year),,drop=FALSE]
  })
  names(parts) <- ids
  regions <- lapply(parts,function(x) ms_ratio_moments(x$Value))
  observed <- regions[["Observed"]]
  ellipsoids <- lapply(regions,function(r) ms_ratio_region(r$center,r$cov))
  if(any(vapply(ellipsoids,is.null,logical(1)))) stop("Non-estimable L-ratio sampling covariance.")
  directions <- ms_hist_regional_directions()
  scores <- do.call(rbind,lapply(ids,function(id){
    r <- regions[[id]]; x <- parts[[id]]
    c3 <- r$center; S <- r$cov
    ov <- ms_hist_regional_overlap(ellipsoids[["Observed"]],ellipsoids[[id]],directions)
    distance <- sqrt(stats::mahalanobis(c3,observed$center,observed$cov))
    data.frame(Series=id,Model=x$Model[1],Scenario=x$Scenario[1],Realization=x$Realization[1],
               N=length(years),First=min(years),Last=max(years),L1=mean(x$Value),
               LCV=c3[1],Lskew=c3[2],Lkurt=c3[3],Cov22=S[1,1],Cov23=S[1,2],Cov24=S[1,3],
               Cov33=S[2,2],Cov34=S[2,3],Cov44=S[3,3],J50=ov$jaccard[1],J95=ov$jaccard[2],
               D=unname(distance),ValidLMRatios=ms_ratio_admissible(c3),
               LMRatioIssue=lm_ratio_issue(c3),row.names=NULL)
  }))
  annual <- do.call(rbind,parts); rownames(annual) <- rownames(scores) <- NULL
  list(annual=annual,years=years,regions=regions,scores=scores)
}

ratio3d_data <- function(precip,flow,weather) {
  compare <- function(x,z,comp,period) {
    stats <- reviewer_regions_from_annual(x,z)$scores
    data.frame(Comparison=comp,Period=period,stats,check.names=FALSE)
  }
  climate_years <- precip$Year[precip$Series=="Observed" & is.finite(precip$Value)]
  flow_years <- flow$Year[flow$Series=="Observed" & is.finite(flow$Value)]
  years <- sort(intersect(climate_years,flow_years))
  if(length(years)<10L || anyDuplicated(weather$Year))stop("Insufficient common seasons or duplicate weather-driven years.")
  mid <- length(years)%/%2L
  periods <- list(Early=head(years,mid),Late=tail(years,length(years)-mid))
  weather_min <- weather$VIC[match(years,weather$Year)]
  if(any(!is.finite(weather_min) | weather_min<0))stop("Incomplete weather-driven VIC record.")
  vars <- c("Year","Series","Model","Scenario","Realization","Value")
  flow_with_weather <- rbind(flow[vars],data.frame(Year=years,Series="PNWNAmet",Model="PNWNAmet",
       Scenario="weather",Realization="",Value=weather_min))
  climate_scores <- do.call(rbind,lapply(names(periods),function(p)compare(precip,periods[[p]],"Climate_common",p)))
  flow_scores <- do.call(rbind,lapply(names(periods),function(p)compare(flow_with_weather,periods[[p]],"Flow_common",p)))
  transfer <- cross_transfer(precip,flow,weather)
  display <- function(method,column) {
    ref <- transfer$scores[transfer$scores$Method=="Observed Goat",]
    model <- transfer$scores[transfer$scores$Method==method,]
    stopifnot(nrow(ref)==1L,nrow(model)==18L,all(ref$N==length(periods$Late)))
    r <- rbind(ref,model)
    data.frame(Comparison="Held_out_Goat",Period=column,r,check.names=FALSE)
  }
  methods <- rbind(display("Raw VIC flow","Early"),display("GCM precipitation transfer","Late"))
  plotcols <- c("Comparison","Period","Series","Model","Scenario","Realization","N","First","Last",
        "LCV","Lskew","Lkurt","Cov22","Cov23","Cov24","Cov33","Cov34","Cov44","J50","J95","D")
  scores <- rbind(climate_scores[plotcols],flow_scores[plotcols],methods[plotcols])
  scores$Column <- ifelse(scores$Comparison=="Held_out_Goat",
      ifelse(scores$Period=="Early","Raw VIC","Precipitation transfer"),scores$Period)
  stopifnot(!anyDuplicated(scores[c("Comparison","Column","Series")]))
  list(scores=scores,years=data.frame(Period=rep(names(periods),lengths(periods)),Year=unlist(periods,use.names=FALSE)),
       transfer=transfer,raw_scores=rbind(climate_scores,flow_scores))
}

reviewer_routed <- function(run_dir,archive_dir,observed_annual) {
  index <- utils::read.csv(file.path(archive_dir,"matched_runs.csv"),stringsAsFactors=FALSE)
  required <- c("Series","Model","Scenario","FlowRealization","FlowReach","FlowFile","HistoricalThroughYear")
  stopifnot(all(required %in% names(index)),nrow(index)==18L,!anyDuplicated(index$Series),
            all(index$FlowReach==5025197),all(index$HistoricalThroughYear==2014),
            all(index$FlowRealization==index$ClimateRealization),length(unique(index$FlowFile))==1L)
  file <- file.path(archive_dir,unique(index$FlowFile))
  ff <- utils::read.csv(file,stringsAsFactors=FALSE)
  trg <- observed_annual
  yy <- trg$Year[trg$Year>=1950L & trg$Year<=2014L & is.finite(trg$Goat)]
  if(!length(yy))stop("No overlapping observed Goat and simulated VIC seasons.")
  dates <- as.vector(t(outer(as.character(yy),sprintf("%02d",1:30),function(y,d) paste0(y,"-09-",d))))
  ff <- ff[ff$Date %in% dates,,drop=FALSE]
  if(!setequal(unique(ff$Series), index$Series)) stop("Routed series do not match the verified member manifest.")
  by_series <- split(ff,ff$Series)
  series <- list(); audit <- list()
  series[[1L]] <- data.frame(Year=yy,Series="Observed",Model="Observed",Scenario="Observed",Realization="",
    Value=trg$Goat[match(yy,trg$Year)],stringsAsFactors=FALSE)
  for(model in unique(index$Model)) {
    f <- index[index$Model==model,]
    f <- f[match(c("ssp245","ssp585"),f$Scenario),]
    stopifnot(!anyNA(f$Series),length(unique(f$FlowRealization))==1L)
    get_flow <- function(j) {
      d <- by_series[[f$Series[j]]]
      stopifnot(nrow(d)==length(dates), !anyDuplicated(d$Date),all(d$Model==model),all(d$Scenario==f$Scenario[j]))
      d <- d[match(dates,d$Date),]
      if(anyNA(d$Date)||any(!is.finite(d$Flow))||any(d$Flow<0)) stop("Invalid complete September routed series.")
      unname(d$Flow)
    }
    a <- get_flow(1); b <- get_flow(2)
    mins <- function(v) apply(matrix(v,nrow=length(yy),byrow=TRUE),1L,function(z)
      min(vapply(1:26,function(i) mean(z[i:(i+4L)]),numeric(1))))
    av <- mins(a); bv <- mins(b)
    identical_seasons <- identical(av,bv)
    # Even if seasonal summaries match, distinct source histories stay traceable in the audit.
    audit[[model]] <- data.frame(Model=model,Realization=f$FlowRealization[1],StartYear=min(yy),
      EndYear=max(yy),Years=length(yy),ComparedSeptemberDays=length(a),DistinctDailyValues=sum(a!=b),
      MaxDailyDifference_m3s=max(abs(a-b)),DistinctAnnualMinima=sum(av!=bv),MaxAnnualDifference_m3s=max(abs(av-bv)))
    for(j in if(identical_seasons) 1L else 1:2) {
      series[[length(series)+1L]] <- data.frame(Year=yy,Series=if(identical_seasons)model else f$Series[j],
        Model=model,Scenario=if(identical_seasons)"historical" else f$Scenario[j],
        Realization=f$FlowRealization[j],Value=list(av,bv)[[j]])
    }
  }
  ans <- pooled_annual_records(do.call(rbind,series),yy)
  ans$audit <- do.call(rbind,audit); ans$manifest <- index; ans
}

pooled_annual_records <- function(annual, years) {
  years <- sort(unique(as.integer(years)))
  stopifnot(!anyDuplicated(annual[c("Series","Year")]), !anyNA(annual$Value),
            all(is.finite(annual$Value)), all(annual$Value>=0),
            all(vapply(split(annual$Year,annual$Series),function(y)identical(sort(as.integer(y)),years),logical(1))))
  rownames(annual) <- NULL
  list(annual=annual,years=years)
}

goat_climate_dates <- function(calendar) {
  if (calendar == "360_day") {
    return(sprintf("%04d-%02d-%02d", rep(1950:2100, each = 360),
                   rep(rep(1:12, each = 30), times = 151), rep(1:30, times = 151 * 12)))
  }
  gregorian <- seq.Date(as.Date("1950-01-01"), as.Date("2100-12-31"), by = "day")
  if (calendar %in% c("noleap", "365_day")) {
    gregorian <- gregorian[format(gregorian, "%m-%d") != "02-29"]
  } else if (!calendar %in% c("standard", "gregorian", "proleptic_gregorian")) {
    stop("Unsupported source calendar: ", calendar)
  }
  as.character(gregorian)
}

goat_flow_models <- function() {
  c("CNRM-ESM2-1", "FGOALS-g3", "IPSL-CM6A-LR", "MIROC-ES2L",
    "MPI-ESM1-2-HR", "MRI-ESM2-0", "NorESM2-LM", "TaiESM1", "UKESM1-0-LL")
}

goat_check_climate_target <- function(climate, target) {
  fields <- c("TargetClimateID","TargetStationID","RequestedLatitude","RequestedLongitude",
              "GridLatitude","GridLongitude","GridLatitudeOrigin","GridLongitudeOrigin",
              "GridLatitudeStep","GridLongitudeStep")
  err <- function() stop("The climate inputs must use the nearest CanDCS-M6 cell to ECCC Creston 1142160. Run the script in fresh mode.")
  if (!all(fields %in% names(climate)) || !nrow(climate)) err()
  if (!all(is.finite(as.matrix(climate[fields[-(1:2)]]))) ||
      anyNA(climate[fields[1:2]]) || any(as.character(climate$TargetClimateID)!=target$ClimateID) ||
      any(as.character(climate$TargetStationID)!=target$StationID) ||
      any(abs(climate$RequestedLatitude-target$Latitude) > 1e-8) ||
      any(abs(climate$RequestedLongitude-target$Longitude) > 1e-8)) err()
  for (axis in c("Latitude", "Longitude")) {
    at <- climate[[paste0("Grid",axis,"Origin")]]
    step <- climate[[paste0("Grid",axis,"Step")]]
    if (any(step <= 0)) err()
    expected <- at + round((target[[axis]] - at)/step)*step
    center <- climate[[paste0("Grid",axis)]]
    if (any(abs(center - expected)>0.000006) || diff(range(center))>0.00001) err()
  }
  invisible(TRUE)
}

goat_creston_target <- function(observed_dir) {
  path <- file.path(observed_dir, "Creston", "source", "stations", "1142160.csv")
  if (!file.exists(path)) stop("Missing downloaded ECCC Creston station metadata: ", path)
  station <- utils::read.csv(path, colClasses="character", stringsAsFactors=FALSE, check.names=FALSE)
  fields <- c("CLIMATE_IDENTIFIER","STN_ID","STATION_NAME","x","y")
  if (!all(fields %in% names(station)) || nrow(station) != 1L ||
      !identical(station$CLIMATE_IDENTIFIER,"1142160") || !identical(station$STN_ID,"1111") ||
      !identical(toupper(trimws(station$STATION_NAME)), "CRESTON")) stop("Invalid primary Creston station metadata.")
  lat <- as.numeric(station$y)
  lon <- as.numeric(station$x)
  if (!is.finite(lat) || !is.finite(lon) || lat < -90 || lat > 90 || lon < -180 || lon > 180) {
    stop("Invalid ECCC decimal geographic coordinates for Creston.")
  }
  data.frame(ClimateID=station$CLIMATE_IDENTIFIER, StationID=station$STN_ID,
             StationName=station$STATION_NAME, Latitude=lat, Longitude=lon, stringsAsFactors=FALSE)
}

reviewer_climate <- function(run_dir,climate_dir=file.path(run_dir,"Goat_CMIP6_Inputs"),
                             subset_years=NULL) {
  obsdir <- file.path(run_dir,"Fresh_Observations")
  obsfile <- file.path(obsdir,"Creston","daily","1142160.csv.gz")
  index <- utils::read.csv(file.path(climate_dir,"matched_runs.csv"),stringsAsFactors=FALSE)
  manifest <- utils::read.csv(file.path(climate_dir,"Climate","Climate_manifest.csv"),stringsAsFactors=FALSE)
  target <- goat_creston_target(obsdir)
  goat_check_climate_target(manifest,target)
  models <- goat_flow_models()
  scenarios <- c("ssp245","ssp585")
  wanted <- as.vector(outer(models,scenarios,paste,sep="_"))
  stopifnot(setequal(index$Series,wanted),!anyDuplicated(index$Series),
            setequal(manifest$Series,wanted),!anyDuplicated(manifest$Series))
  index <- index[match(wanted,index$Series),,drop=FALSE]
  manifest <- manifest[match(wanted,manifest$Series),,drop=FALSE]
  paths <- file.path(climate_dir,index$ClimateFile)
  stopifnot(all(file.exists(paths)),all(index$ClimateFile==manifest$DailyFile),
    all(index$HistoricalThroughYear==2014L),all(index$ScenarioFromYear==2015L),
    all(index$FlowRealization==index$ClimateRealization),
    all(index$ClimateRealization==manifest$Realization),
    all(index$Model==manifest$Model),all(index$Scenario==manifest$Scenario),
    all(index$ClimateCalendar==manifest$Calendar),
    all(index$ClimateGridLatitude==manifest$GridLatitude),
    all(index$ClimateGridLongitude==manifest$GridLongitude),
    all(index$ClimateTargetID==target$ClimateID),all(index$ClimateTargetName==target$StationName),
    all(index$Series==paste(index$Model,index$Scenario,sep="_")),
    all(unname(tools::md5sum(paths))==manifest$MD5))
  full_years <- 1950:2014
  station <- utils::read.csv(obsfile,stringsAsFactors=FALSE,
                             colClasses=c(Date="character",ClimateID="character",StationID="character"))
  stopifnot(!anyDuplicated(station$Date),all(station$ClimateID==target$ClimateID),
            all(station$StationID==target$StationID))
  # Count all dates as well as all finite values. An unreported wet day cannot
  # silently become a zero in a monthly total. Climate-only completeness permits
  # seasons with missing Goat discharge or missing station temperature.
  dates <- as.vector(t(outer(full_years,c(sprintf("08-%02d",1:31),sprintf("09-%02d",1:30)),paste,sep="-")))
  x <- station$Precip_mm[match(dates,station$Date)]
  if(any(x<0,na.rm=TRUE)) stop("Negative daily precipitation in the Creston observations.")
  rain <- matrix(x,nrow=length(full_years),byrow=TRUE)
  total <- rowSums(rain)
  available <- rowSums(is.finite(rain))
  year_table <- data.frame(Year=full_years,CrestonExpectedDays=61L,CrestonCompleteDays=available,
                           CrestonAugSep_mm=total,Used=is.finite(total))
  if(!is.null(subset_years)) year_table$Used <- year_table$Used & full_years %in% subset_years
  years <- year_table$Year[year_table$Used]
  station_annual <- data.frame(Year=years,Series="Observed",Model="Observed",Scenario="Observed",
                                Realization=NA_character_,Value=total[match(years,full_years)])
  series <- list(Observed=station_annual)
  audit <- list()
  full_sums <- list()
  for(model in models) {
    ix <- which(index$Model==model)
    ix <- ix[match(scenarios,index$Scenario[ix])]
    stopifnot(length(ix)==2L,length(unique(index$ClimateRealization[ix]))==1L,
              length(unique(index$ClimateCalendar[ix]))==1L)
    calendar <- index$ClimateCalendar[ix[1]]
    expected <- goat_climate_dates(calendar)
    expected <- expected[substr(expected,1,4)<="2014"]
    is_summer <- substr(expected,6,7) %in% c("08","09")
    summer_year <- as.integer(substr(expected[is_summer],1,4))
    per_season <- if(calendar=="360_day") 60L else 61L
    stopifnot(all(table(summer_year)==per_season))
    precip <- lapply(ix,function(i){
      # Only load the two dataset columns used in this comparison.
      cols <- names(utils::read.csv(paths[i],nrows=0L))
      if(!all(c("Date","Precip_mm") %in% cols)) stop("Missing daily climate fields: ",model)
      classes <- ifelse(cols=="Date","character",ifelse(cols=="Precip_mm","numeric","NULL"))
      z <- utils::read.csv(paths[i],colClasses=classes,stringsAsFactors=FALSE)
      z <- z[substr(z$Date,1,4)<="2014",,drop=FALSE]
      if(!identical(z$Date,expected) || any(!is.finite(z$Precip_mm)) || any(z$Precip_mm<0))
        stop("Incomplete model-calendar history or invalid precipitation: ",index$Series[i])
      z$Precip_mm
    })
    totals <- lapply(precip,function(x) {
      z <- rowsum(x[is_summer],summer_year,reorder=TRUE)
      stopifnot(identical(as.integer(rownames(z)),full_years))
      as.numeric(z)
    })
    daily_diff <- abs(precip[[1]]-precip[[2]])
    sum_diff <- abs(totals[[1]]-totals[[2]])
    common <- full_years %in% years
    use_both <- any(sum_diff[common]>0)
    audit[[model]] <- data.frame(Model=model,Realization=index$ClimateRealization[ix[1]],
      ClimateCalendar=calendar,Start=1950L,End=2014L,CompleteCommonSeasons=length(years),
      AugSepCalendarDays=per_season,HistoricalDays=length(daily_diff),
      DifferingHistoricalDailyPrecip=sum(daily_diff>0),MaxHistoricalDailyDifference_mm=max(daily_diff),
      DifferingHistoricalAugSepDailyPrecip=sum(daily_diff[is_summer]>0),
      MaxHistoricalAugSepDailyDifference_mm=max(daily_diff[is_summer]),
      DifferingCommonAugSepTotals=sum(sum_diff[common]>0),MaxCommonAugSepTotalDifference_mm=max(sum_diff[common]),
      PlottedBranches=if(use_both)2L else 1L)
    for(j in 1:2) {
      i <- ix[j]
      id <- if(use_both) index$Series[i] else model
      row <- data.frame(Year=full_years,Series=index$Series[i],Model=model,Scenario=scenarios[j],
                        Realization=index$ClimateRealization[i],Value=totals[[j]])
      full_sums[[index$Series[i]]] <- row
      if(!use_both && j==2L) next
      row$Series <- id
      if(!use_both) row$Scenario <- "historical"
      series[[id]] <- row[common,]
    }
  }
  out <- pooled_annual_records(do.call(rbind,series),years)
  out$audit <- do.call(rbind,audit); rownames(out$audit) <- NULL
  out$manifest <- index
  out$manifest$ClimateUnits <- "mm/day"
  out$manifest$DailyFileMD5 <- manifest$MD5
  out$manifest$CrestonClimateID <- target$ClimateID
  out$year_table <- year_table
  out$all_historical_sums <- do.call(rbind,full_sums)
  out
}

wsc_read_historical <- function(path, station) {
  x <- utils::read.csv(path, check.names=FALSE, stringsAsFactors=FALSE, colClasses="character",
                       fileEncoding="UTF-8-BOM", na.strings=character(0))
  names(x) <- trimws(names(x))
  if (ncol(x) != 5L || !identical(names(x)[1:2],c("ID","Date")) ||
      !startsWith(names(x)[3],"Parameter/") || !startsWith(names(x)[4],"Value/") ||
      !startsWith(names(x)[5],"Symbol/") || nrow(x)==0L || any(x[[1]] != station) ||
      !all(startsWith(x[[3]], "discharge/"))) stop("Unexpected WSC data response for ",station)
  dates <- as.Date(x[[2]],format="%Y-%m-%d")
  val <- suppressWarnings(as.numeric(x[[4]]))
  if (anyNA(dates) || any(x[[2]]!=format(dates,"%Y-%m-%d")) || anyDuplicated(dates) ||
      any(!is.finite(val)) || any(val<0)) stop("Invalid date or daily mean discharge for ",station)
  data.frame(Date=x[[2]], Flow=val, Status="Approved", Flag=x[[5]],
             Grade="",Qualifiers="",Qualifier="",SourceApproval="",Source="Historical",
             stringsAsFactors=FALSE)[order(dates),]
}

weather_l1_sept_min <- function(daily) {
  q <- as.numeric(daily$Flow)
  if (anyDuplicated(daily$Date) || any(is.finite(q) & q<0)) stop("Invalid daily flow record.")
  use <- substr(daily$Date,6,7)=="09" & is.finite(q)
  if("Status" %in% names(daily)) use <- use & daily$Status %in% "Approved"
  v <- stats::setNames(q[use],daily$Date[use])
  v <- v[order(names(v))]
  vapply(split(v,substr(names(v),1,4)),function(x) {
    if (!identical(substr(names(x),9,10),sprintf("%02d",1:30))) return(NA_real_)
    min(vapply(1:26,function(i) mean(x[i:(i+4)]),numeric(1)))
  },numeric(1))
}

goat_flow_read <- function(file, row) {
  header <- readLines(file, n = 7L, warn = FALSE)
  expected_header <- c("Attribute, Value", "Variable, streamflow", paste("Outlet,", row$Reach),
                       paste("Scenario,", row$CatalogScenario), paste("Model,", row$Model),
                       "", "Time, streamflow (m**3 s**-1)")
  if (!identical(trimws(header), expected_header)) stop("Wrong reach, scenario, model, variable or units in CSV preamble.")
  values <- utils::read.csv(file, skip = 7L, header = FALSE, col.names = c("datetime", "Flow"),
                            colClasses = c("character", "character"), strip.white = TRUE)
  dates <- seq.Date(as.Date(row$Start), as.Date(row$End), by = "day")
  if (nrow(values) != row$Days || !identical(values$datetime, paste(dates, "00:00:00"))) {
    stop("Daily timestamps do not match the complete catalog interval.")
  }
  # Validate numerically, then write PCIC's original decimals without rounding.
  q <- suppressWarnings(as.numeric(values$Flow))
  if (any(!is.finite(q)) || any(q < 0)) stop("Invalid or missing daily streamflow.")
  data.frame(Model = row$Model, Scenario = row$Scenario, Series = row$Series,
             Date = as.character(dates), Flow = values$Flow, stringsAsFactors = FALSE)
}

weather_l1_catalog <- function(path, reach) {
  catalog <- jsonlite::fromJSON(path)
  x <- catalog$timeseries
  if (!identical(as.character(catalog$id),reach) || !is.data.frame(x) ||
      !all(c("variable","model","scenario","start_time","end_time","num_times","id","data_uri") %in% names(x)))
    stop("Unexpected PCIC reach catalogue.")
  x <- x[x$variable=="streamflow" & x$model=="PNWNAmet" & x$scenario=="historical",,drop=FALSE]
  if (nrow(x)!=1L) stop("Expected one PNWNAmet historical streamflow series.")
  uri <- paste0("/outlets/",reach,"/timeseries/",x$id,"/data")
  day_count <- as.integer(as.Date(x$end_time)-as.Date(x$start_time))+1L
  if(!identical(as.character(x$data_uri),uri) || !grepl("^[0-9]+$",x$id) || x$num_times!=day_count)
    stop("Invalid PCIC reference time-series metadata.")
  data.frame(Reach=reach, Model=x$model, CatalogScenario=x$scenario, Scenario=x$scenario,
             Series="PNWNAmet_historical", ID=x$id, Start=x$start_time,End=x$end_time,
             Days=day_count, URL=paste0("https://services.pacificclimate.org/hydromosaic",uri,"?format=csv"))
}

goat_flow_publish <- function(source, target) {
  if (!file.rename(source, target)) {
    stop("Could not replace ", target, " with a validated file.")
  }
}

goat_flow_cached <- function(url, path, validate, refresh, expected_md5 = NULL) {
  if (file.exists(path) && !refresh) {
    cached <- tryCatch({
      if (!is.null(expected_md5) && !identical(unname(tools::md5sum(path)), expected_md5)) {
        stop("File checksum differs from the previous successful run.")
      }
      validate(path)
    }, error = function(e) {
      message("Replacing invalid flow cache ", basename(path), ": ", conditionMessage(e))
      NULL
    })
    if (!is.null(cached)) return(cached)
  }
  if (!isTRUE(getOption("goat.downloader_mode",FALSE)))
    stop("Missing or invalid cached routed flow ",path,". Run Downloader.R first.",call.=FALSE)
  temporary <- tempfile("pcic-flow-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  for (attempt in seq_len(3L)) {
    result <- tryCatch({
      status <- suppressWarnings(utils::download.file(url, temporary, quiet = TRUE,
                                                       method = "libcurl", mode = "wb"))
      if (status != 0L || file.size(temporary) == 0) stop("Empty or unsuccessful download.")
      validate(temporary)
    }, error = identity)
    if (!inherits(result, "error")) {
      goat_flow_publish(temporary, path)
      return(result)
    }
    if (attempt < 3L) Sys.sleep(2^(attempt - 1L))
  }
  stop("Could not obtain valid flow data from ", url, ": ", conditionMessage(result))
}

weather_l1_inputs <- function(run_dir=NULL,fresh=FALSE,cache_dir="Goat_Historical_Flow_Inputs") {
  if(!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite for the PCIC reach catalogue.")
  if(!dir.exists(cache_dir) && !dir.create(cache_dir,recursive=TRUE)) stop("Cannot create input cache.")
  old_timeout <- getOption("timeout")
  options(timeout=max(old_timeout,240))
  on.exit(options(timeout=old_timeout),add=TRUE)
  roots <- if (is.null(run_dir)) getwd() else run_dir
  roots <- unique(c(roots,if(basename(roots) %in% c("Fresh_Observations","Goat_CMIP6_Inputs","Flow")) dirname(roots)))
  reach <- "5025197"
  files_used <- list()
  choose_source <- function(paths,default) {
    present <- if(!fresh) paths[file.exists(paths)] else character()
    if(length(present)) return(present[1])
    file.path(cache_dir,default)
  }
  flow_raw <- file.path(unique(c(file.path(roots,"Goat_CMIP6_Inputs","Flow"),file.path(roots,"Flow"),roots)),"raw",reach)
  catalog_url <- paste0("https://services.pacificclimate.org/hydromosaic/outlets/",reach)
  catalog_file <- choose_source(file.path(flow_raw,"catalog.json"),"PCIC_Goat_catalog.json")
  row <- goat_flow_cached(catalog_url,catalog_file,function(p) weather_l1_catalog(p,reach),fresh)
  raw_name <- paste0(row$Series,"_",row$ID,".csv")
  pcic_file <- choose_source(file.path(flow_raw,raw_name),raw_name)
  vic <- goat_flow_cached(row$URL,pcic_file,function(p) goat_flow_read(p,row),fresh)
  ledger <- function(source,id,url,path,first,last,n) data.frame(Source=source,ID=id,SourceURL=url,
    Path=normalizePath(path),FirstDate=first,LastDate=last,Rows=n,MD5=unname(tools::md5sum(path)),
    stringsAsFactors=FALSE)
  files_used[[1]] <- ledger("PCIC channel-scale reach catalogue",reach,catalog_url,catalog_file,row$Start,row$End,NA_integer_)
  files_used[[2]] <- ledger("PCIC observation-weather-driven VIC-GL–Raven",as.character(row$ID),row$URL,pcic_file,
                           min(vic$Date),max(vic$Date),nrow(vic))
  series <- list(VIC=weather_l1_sept_min(vic))
  stations <- c(Goat="08NH004", Arrow="08NH084")
  for(site in names(stations)) {
    id <- unname(stations[site])
    raw_name <- paste0(id,"_WSC_historical_daily.csv")
    obs_dirs <- unique(c(file.path(roots,"Fresh_Observations"),roots))
    previous <- c(file.path(obs_dirs,"WSC_raw",raw_name),file.path(obs_dirs,paste0("daily_",id,".csv")))
    path <- choose_source(previous,raw_name)
    url <- paste0("https://wateroffice.ec.gc.ca/services/daily_data/csv/inline?stations%5B%5D=",id,
            "&parameters%5B%5D=flow&start_date=1900-01-01&end_date=",row$End)
    # A prior complete download can cover a longer period than this validation.
    for(m in file.path(obs_dirs,"WSC_download_manifest.csv")) {
      if(fresh || !file.exists(m) || !path %in% previous) next
      archive <- utils::read.csv(m,stringsAsFactors=FALSE)
      historical <- if("Source" %in% names(archive)) archive$Source=="historical" else rep(TRUE,nrow(archive))
      hit <- which(archive$Station==id & historical)
      if(length(hit)==1L) {url <- archive$SourceURL[hit]; break}
    }
    if(identical(basename(path),paste0("daily_",id,".csv"))) {
      d <- utils::read.csv(path,stringsAsFactors=FALSE)
      if(!all(c("Date","Flow","Status","Source") %in% names(d))) stop("Unexpected normalized WSC file.")
      d <- d[d$Source=="Historical" & d$Status=="Approved",]
    } else d <- goat_flow_cached(url,path,function(p) wsc_read_historical(p,id),fresh)
    files_used[[length(files_used)+1L]] <- ledger(paste("WSC",site,"daily discharge"),id,url,path,min(d$Date),max(d$Date),nrow(d))
    series[[site]] <- weather_l1_sept_min(d[d$Date<=row$End,,drop=FALSE])
  }
  first <- min(as.integer(unlist(lapply(series,names),use.names=FALSE)))
  years <- seq.int(first,as.integer(substr(row$End,1,4)))
  annual <- data.frame(Year=years)
  for(site in c("Goat","Arrow","VIC")) annual[[site]] <- unname(series[[site]][as.character(years)])
  list(annual=annual,manifest=do.call(rbind,files_used))
}

}, envir=historical)
measured <- new.env(parent=globalenv())
measured$lm_ratio_issue <- lm_ratio_issue
evalq({
obs_three_rolling_data <- function(run_dir) {
  obs <- file.path(run_dir, "Fresh_Observations")
  flow <- utils::read.csv(file.path(obs, "daily_08NH004.csv"), stringsAsFactors = FALSE)
  rain <- utils::read.csv(file.path(obs, "Creston", "daily", "1142160.csv.gz"),
                          stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(flow$Date), !anyDuplicated(rain$Date),
            all(as.character(rain$ClimateID) == "1142160"))

  flow <- flow[substr(flow$Date, 6L, 7L) == "09" & flow$Status %in% "Approved", ]
  flow <- flow[order(flow$Date), ]
  minimum <- function(d) {
    if (!identical(substr(d$Date, 9L, 10L), sprintf("%02d", 1:30)) ||
        any(!is.finite(d$Flow))) return(NA_real_)
    min(vapply(1:26, function(j) mean(d$Flow[j:(j + 4L)]), numeric(1)))
  }
  goat <- vapply(split(flow, substr(flow$Date, 1L, 4L)), minimum, numeric(1))
  rain <- rain[substr(rain$Date, 6L, 7L) %in% c("08", "09"), ]
  required_days <- c(sprintf("08-%02d", 1:31), sprintf("09-%02d", 1:30))
  rain <- rain[order(rain$Date), ]
  total <- function(d) {
    if (!identical(substr(d$Date, 6L, 10L), required_days) ||
        any(!is.finite(d$Precip_mm))) return(NA_real_)
    sum(d$Precip_mm)
  }
  creston <- vapply(split(rain, substr(rain$Date, 1L, 4L)), total, numeric(1))
  years <- sort(as.integer(intersect(names(goat)[is.finite(goat)],
                                     names(creston)[is.finite(creston)])))
  n <- goat_window_size()
  if (length(years) < n) stop(goat_window_label("Fewer than 40 complete paired seasons are available."))
  ratios <- function(x) as.numeric(lmomco::lmoms(x, nmom = 4)$ratios[2:4])
  windows <- lapply(seq_len(length(years) - n + 1L), function(i) {
    y <- years[i:(i + n - 1L)]
    q <- ratios(goat[as.character(y)])
    p <- ratios(creston[as.character(y)])
    data.frame(StartYear = y[1], EndYear = y[n], WindowN = n, Years = paste(y, collapse = " "),
               Goat_LCV = q[1], Goat_Lskewness = q[2], Goat_Lkurtosis = q[3],
               Creston_LCV = p[1], Creston_Lskewness = p[2], Creston_Lkurtosis = p[3],
               Goat_ValidLMRatios=!nzchar(lm_ratio_issue(q)),Goat_LMRatioIssue=lm_ratio_issue(q),
               Creston_ValidLMRatios=!nzchar(lm_ratio_issue(p)),Creston_LMRatioIssue=lm_ratio_issue(p))
  })
  do.call(rbind, windows)
}

}, envir=measured)
# ============================================================================
# Cached model inputs and model-calendar extraction
# ============================================================================
model <- new.env(parent=goat)
evalq({
goat_future_inputs <- function(input_dir,source_dir=NULL) {
  archive <- file.path(input_dir,"Goat_CMIP6_Inputs")
  index <- utils::read.csv(file.path(archive,"matched_runs.csv"),stringsAsFactors=FALSE)
  ids <- index$Series
  stopifnot(nrow(index)==18L,!anyDuplicated(ids),all(table(index$Scenario)==9L),all(index$FlowReach==5025197),
            all(index$ClimateRealization==index$FlowRealization),all(index$HistoricalThroughYear==2014),
            all(index$ScenarioFromYear==2015),length(unique(index$FlowFile))==1L)
  cols <- function(path,keep) {
    hdr <- names(utils::read.csv(path,nrows=0L))
    if(!all(names(keep) %in% hdr))stop("Missing required fields in ",path)
    classes <- setNames(rep("NULL",length(hdr)),hdr); classes[names(keep)]<-keep
    utils::read.csv(path,colClasses=classes,stringsAsFactors=FALSE)
  }
  daily <- cols(file.path(archive,index$FlowFile[1]),
                c(Date="character",Series="character",Flow="numeric"))
  daily <- daily[substr(daily$Date,6L,7L)=="09",]
  flow <- split(daily,daily$Series); rm(daily)
  if(!setequal(names(flow),ids))stop("Routed series mismatch.")
  years <- 1950:2100
  date_grid <- function(years,md) as.vector(t(outer(years,md,paste,sep="-")))
  sept <- date_grid(years,sprintf("09-%02d",1:30))
  minima <- function(x) {
    a <- matrix(x,ncol=30L,byrow=TRUE)
    mins <- a[,1:5,drop=FALSE]%*%rep(.2,5)
    for(j in 2:26) mins<-pmin(mins,a[,j:(j+4L),drop=FALSE]%*%rep(.2,5))
    as.numeric(mins)
  }
  parts <- vector("list",length(ids))
  for(i in seq_along(ids)) {
    m <- flow[[ids[i]]]
    if(anyDuplicated(m$Date)||!setequal(m$Date,sept))stop("Incomplete routed September in ",ids[i])
    v <- m$Flow[match(sept,m$Date)]
    if(any(!is.finite(v))||any(v<=0))stop("Nonpositive/nonfinite routed daily flow in ",ids[i])
    august_days <- if(index$ClimateCalendar[i]=="360_day")30L else 31L
    should <- date_grid(years,c(sprintf("08-%02d",seq_len(august_days)),sprintf("09-%02d",1:30)))
    rain <- cols(file.path(archive,index$ClimateFile[i]),c(Date="character",Precip_mm="numeric"))
    rain <- rain[substr(rain$Date,6L,7L) %in% c("08","09"),]
    if(anyDuplicated(rain$Date)||!setequal(rain$Date,should))stop("Incomplete model-calendar Aug–Sep in ",ids[i])
    mm <- rain$Precip_mm[match(should,rain$Date)]
    stopifnot(all(is.finite(mm)),all(mm>=0))
    parts[[i]] <- data.frame(Series=ids[i],Model=index$Model[i],Scenario=index$Scenario[i],
             Realization=index$FlowRealization[i],Year=years,RawVIC= minima(v),
             AugSep_mm=rowSums(matrix(mm,nrow=length(years),byrow=TRUE)))
  }
  obs_file <- file.path(input_dir,"Fresh_Observations","daily_08NH004.csv")
  obs <- cols(obs_file,c(Date="character",Flow="numeric",Status="character"))
  stopifnot(!anyDuplicated(obs$Date))
  obs <- obs[obs$Status=="Approved",]
  gauge <- minima(obs$Flow[match(sept,obs$Date)])
  common <- years[is.finite(gauge) & years<=2014L]
  train <- head(common,length(common)%/%2L)
  stopifnot(length(train)>=5L,length(common)>length(train),all(gauge[match(train,years)]>0))

  # Use the canonical regularized fit; source extraction and QDM split are unchanged.
  f <- goat_tau_state$fits[["5"]]
  list(annual=do.call(rbind,parts),index=index,gauge=data.frame(Year=years,Goat=gauge),
       common=common,train=train,
       shape=data.frame(Year=f$train_years,Goat=f$annual$Goat[f$train_indices],
         P=f$annual$P_08_09[f$train_indices],Period="Early"),
       coef=as.numeric(f$beta),
       shape_Goat_issue=lm_ratio_issue(f$point$q_train),
       shape_Precip_issue=lm_ratio_issue(f$point$p_train),
       tau_Q_reference=as.numeric(f$point$q_train),
       tau_P_reference=as.numeric(f$point$p_train))
}

}, envir=model)

# PNWNAmet is the historical gridded weather product from PCIC. Extract its own
# grid cell nearest the ECCC station; its grid differs from CanDCS-M6.
focus_weather_precip <- function(input_root, out) {
  cache <- file.path(input_root, "Historical_Flow_Inputs", "PNWNAmet_precip")
  dir.create(cache, recursive=TRUE, showWarnings=FALSE)
  base <- "https://services.pacificclimate.org/data/gridded_observations/PNWNAmet_pr.nc"
  get_file <- function(url, path, check) {
    if(file.exists(path) && isTRUE(tryCatch(check(path),error=function(e) FALSE))) return(path)
    if (!isTRUE(getOption("goat.downloader_mode",FALSE)))
      stop("Missing PNWNAmet input ",path,". Run Rscript Downloader.R first.",call.=FALSE)
    part <- tempfile(tmpdir=cache)
    on.exit(unlink(part),add=TRUE)
    last_error <- ""
    for(i in seq_len(5L)) {
      ok <- tryCatch({
        handle <- curl::new_handle(timeout=600L, connecttimeout=30L, useragent="GoatRiver-manuscript/1.0")
        curl::curl_download(url, part, handle=handle, quiet=TRUE)
        isTRUE(check(part))
      },error=function(e) {last_error <<- conditionMessage(e); FALSE})
      if(ok) {
        if(!file.rename(part,path)) stop("Cannot publish verified PNWNAmet input.")
        return(path)
      }
      if(i<5L)Sys.sleep(min(20,2^i))
    }
    stop("PCIC PNWNAmet subset failed validation or download: ",url," ",last_error)
  }
  coordinate_url <- paste0(base,".ascii?lat,lon")
  axes_path <- get_file(coordinate_url,file.path(cache,"axes.txt"),function(p) {
    x <- readLines(p,warn=FALSE);length(x)==4L && identical(trimws(x[c(1L,3L)]),c("lat","lon"))
  })
  axes <- readLines(axes_path,warn=FALSE)
  numbers <- function(s) scan(text=gsub("\\[|\\]","",s),sep=",",quiet=TRUE)
  lat <- numbers(axes[2]);lon <- numbers(axes[4])
  target <- utils::read.csv(file.path(input_root,"Goat_CMIP6_Inputs","matched_runs.csv"))[1,]
  y <- which.min(abs(lat-target$ClimateStationLatitude))
  x <- which.min(abs(lon-target$ClimateStationLongitude))
  stopifnot(length(lat)==512L,length(lon)==1088L,all(diff(lat)<0),all(diff(lon)>0))
  days <- seq(as.Date("1945-01-01"),as.Date("2012-12-31"),by="day")
  cell <- sprintf("pr[0:1:%d][%d][%d]",length(days)-1L,y-1L,x-1L)
  query <- paste0(base,".nc?",gsub("]","%5D",gsub("[","%5B",cell,fixed=TRUE),fixed=TRUE))
  read_daily <- function(p) {
    nc <- ncdf4::nc_open(p)
    on.exit(ncdf4::nc_close(nc))
    d <- ncdf4::ncvar_get(nc,"pr")
    when <- ncdf4::ncvar_get(nc,"time")
    stopifnot(identical(nc$var$pr$units,"mm/day"),
      startsWith(nc$dim$time$units,"days since 1945-01-01"),length(d)==length(days),
      all(when==seq_along(days)-1L),all(is.finite(d)),all(d>=0),
      abs(ncdf4::ncvar_get(nc,"lat")-lat[y])<1e-8,abs(ncdf4::ncvar_get(nc,"lon")-lon[x])<1e-8)
    data.frame(Date=days,Precip_mm=as.numeric(d))
  }
  file <- get_file(query,file.path(cache,sprintf("PNWNAmet_pr_y%d_x%d.nc",y-1L,x-1L)),function(p) {read_daily(p); TRUE})
  d <- read_daily(file);chosen <- format(d$Date,"%m") %in% c("08","09")
  by_year <- split(d$Precip_mm[chosen],format(d$Date[chosen],"%Y"))
  stopifnot(length(by_year)==68L,all(lengths(by_year)==61L))
  annual <- data.frame(Year=as.integer(names(by_year)),Value=unname(vapply(by_year,sum,numeric(1))))
  utils::write.csv(annual,file.path(out,"PNWNAmet_AugSep.csv"),row.names=FALSE)
  utils::write.csv(data.frame(Product="PCIC PNWNAmet",Variable="Daily total precipitation",Units="mm/day",
    Station=target$ClimateTargetID,StationLatitude=target$ClimateStationLatitude,StationLongitude=target$ClimateStationLongitude,
    GridLatitude=lat[y],GridLongitude=lon[x],ZeroBasedLatitudeIndex=y-1L,ZeroBasedLongitudeIndex=x-1L,
    First=as.character(days[1]),Last=as.character(tail(days,1)),Days=length(days),SourceURL=query,MD5=unname(tools::md5sum(file))),
    file.path(out,"PNWNAmet_precipitation_source.csv"),row.names=FALSE)
  annual
}


# ============================================================================
# Input preparation, maps and historical figures
# ============================================================================
focus_input_root <- function(input_dir=NULL) {
  # Use a stable cache; never create a new input folder as a side effect.
  root <- if (is.null(input_dir)) file.path(goat$ms_rscript_folder(),"study_inputs") else path.expand(input_dir)
  if (dir.exists(file.path(root,"study_inputs"))) root <- file.path(root,"study_inputs")
  if (!dir.exists(root)) stop("Missing study inputs: ",root,
      "\nRun Rscript Downloader.R first.",call.=FALSE)
  root <- normalizePath(root,mustWork=TRUE)
  required <- c("Fresh_Observations/Creston/daily/1142160.csv.gz",
    "Fresh_Observations/daily_08NH004.csv",
    "Fresh_Observations/daily_08NH084.csv",
    "Fresh_Observations/daily_08NH115.csv",
    "Goat_CMIP6_Inputs/matched_runs.csv",
    "Goat_CMIP6_Inputs/Flow/streamflow_reference.csv.gz",
    "Goat_CMIP6_Inputs/Flow/streamflow_scenarios.csv.gz",
    "Historical_Flow_Inputs/PNWNAmet_precip/axes.txt",
    "Hydrofabric/CLRH_08NH004.zip")
  missing <- required[!file.exists(file.path(root,required))]
  if (length(missing)) stop("Incomplete cached study inputs:\n  ",paste(missing,collapse="\n  "),
      "\nRun Rscript Downloader.R to fetch the missing sources.",call.=FALSE)
  index <- utils::read.csv(file.path(root,"Goat_CMIP6_Inputs","matched_runs.csv"),
                           stringsAsFactors=FALSE)
  if(nrow(index)!=18L || !all(c("ClimateFile","FlowFile","Series","Model","Scenario") %in% names(index)) ||
     anyDuplicated(index$Series)) stop("Invalid GCM manifest; rerun Downloader.R.")
  more <- file.path("Goat_CMIP6_Inputs",unique(c(index$ClimateFile,index$FlowFile)))
  absent <- more[!file.exists(file.path(root,more))]
  if(length(absent)) stop("Incomplete model cache:\n  ",paste(absent,collapse="\n  "),
      "\nRun Rscript Downloader.R.",call.=FALSE)
  weather <- list.files(file.path(root,"Historical_Flow_Inputs","PNWNAmet_precip"),
      pattern="^PNWNAmet_pr_y[0-9]+_x[0-9]+[.]nc$",full.names=TRUE)
  if(!length(weather)) stop("Missing cached PNWNAmet precipitation NetCDF. Run Downloader.R.")
  message("Using cached manuscript inputs (no downloading): ",root)
  root
}


focus_station_years <- function(root) {
  f <- file.path(root,"Fresh_Observations","Creston","daily","1142160.csv.gz")
  daily <- utils::read.csv(f,stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(daily$Date),all(daily$ClimateID=="1142160"))
  daily <- daily[substr(daily$Date,6,7) %in% c("08","09"),]
  annual <- lapply(split(daily,substr(daily$Date,1,4)),function(a) {
    y <- as.integer(substr(a$Date[1],1,4)); dates <- seq(as.Date(paste0(y,"-08-01")),by="day",length.out=61)
    x <- a$Precip_mm[match(as.character(dates),a$Date)]
    data.frame(Year=y,Predictor="P_08_09",Unit="mm",Series="Creston",Value=sum(x),CommonComplete=all(is.finite(x)))
  })
  do.call(rbind,annual)
}

focus_qdm_l1_windows <- function(dat) {
  ref <- dat$gauge$Goat[match(dat$train,dat$gauge$Year)]
  per_model <- function(m) {
    m <- m[order(m$Year),]
    fit <- m$RawVIC[match(dat$train,m$Year)]
    stopifnot(all(fit>0),all(ref>0),all(diff(m$Year)==1L))
    point <- function(j) {
      i <- (j-(goat_window_size()-1L)):j;v <- m$RawVIC[i];p <- (rank(v,ties.method="average")-.5)/goat_window_size()
      q <- function(x) as.numeric(stats::quantile(x,p,type=5,names=FALSE))
      mean_flow <- mean(v*q(ref)/q(fit))
      data.frame(Series=m$Series[j],Model=m$Model[j],Scenario=m$Scenario[j],Realization=m$Realization[j],
        StartYear=m$Year[i[1]],EndYear=m$Year[j],N=goat_window_size(),L1=mean_flow)
    }
    do.call(rbind,lapply(goat_window_size():nrow(m),point))
  }
  ans <- do.call(rbind,lapply(split(dat$annual,dat$annual$Series),per_model))
  rownames(ans)<-NULL
  goat_assert_members(ans)
  expected <- table(dat$annual$Series)-goat_window_size()+1L
  actual <- table(ans$Series)
  stopifnot(all(expected>0L),setequal(names(expected),names(actual)),
    nrow(ans)==sum(expected),all(ans$EndYear-ans$StartYear==goat_window_size()-1L),
    all(as.integer(actual[names(expected)])==as.integer(expected)))
  ans
}

focus_prepare <- function(root,data_dir,exclusion_dir=file.path(dirname(data_dir),"Model_exclusion")) {
  dir.create(exclusion_dir,recursive=TRUE,showWarnings=FALSE)
  pieces <- c("Observed","Ellipsoids","Future","SourceAnalysis/Rolling")
  for(p in pieces)dir.create(file.path(data_dir,p),recursive=TRUE,showWarnings=FALSE)
  write <- function(d,p)utils::write.csv(d,file.path(data_dir,p),row.names=FALSE,na="")
  observed <- measured$obs_three_rolling_data(root)
  write(observed,"Observed/Observed_calibration_window_rolling_ratios.csv")
  station <- focus_station_years(root)
  conn <- gzfile(file.path(data_dir,"SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz"),"wt")
  tryCatch(utils::write.csv(station,conn,row.names=FALSE,na=""),finally=close(conn))
  weather_p <- focus_weather_precip(root,file.path(data_dir,"Ellipsoids"))
  hyd <- historical$weather_l1_inputs(root,cache_dir=file.path(root,"Historical_Flow_Inputs"))
  write(hyd$annual,"Observed/Annual_observed_and_weather_driven_minima.csv")
  write(hyd$manifest,"Observed/Observed_and_weather_sources.csv")
  archive <- file.path(root,"Goat_CMIP6_Inputs")
  p <- historical$reviewer_climate(root,archive)$annual
  q <- historical$reviewer_routed(root,archive,hyd$annual)$annual
  fits <- historical$ratio3d_data(p,q,hyd$annual[c("Year","VIC")])
  names6 <- c("Year","Value","Series","Model","Scenario","Realization")
  weather <- function(y,v)data.frame(Year=y,Value=v,Series="PNWNAmet",Model="PNWNAmet",Scenario="weather",Realization="")
  wetp <- rbind(p[p$Series=="Observed",names6],weather(weather_p$Year,weather_p$Value))
  wetq <- rbind(q[q$Series=="Observed",names6],weather(hyd$annual$Year[is.finite(hyd$annual$VIC)],stats::na.omit(hyd$annual$VIC)))
  scores <- fits$scores
  scores$Period[scores$Comparison=="Held_out_Goat"] <- "Late"
  for(period in c("Early","Late")) {
    chosen <- fits$years$Year[fits$years$Period==period]
    w <- historical$reviewer_regions_from_annual(wetp,chosen)$scores
    w <- w[w$Series=="PNWNAmet",];w$Comparison<-"Climate_common";w$Column<-w$Period<-period
    scores <- rbind(scores,w[names(scores)])
  }
  weather_fit <- historical$cross_transfer(wetp,wetq)
  stopifnot(isTRUE(all.equal(weather_fit$coefficients,fits$transfer$coefficients,tolerance=1e-12)))
  transfer <- weather_fit$scores
  transfer <- transfer[transfer$Model=="PNWNAmet" & transfer$Method=="GCM precipitation transfer",]
  stopifnot(nrow(transfer)==1L)
  transfer$Method <- "PNWNAmet precipitation transfer"
  held <- rbind(fits$transfer$scores,transfer)
  scores <- lm_ratio_audit(scores,c("LCV","Lskew","Lkurt"))
  utils::write.csv(scores,file.path(exclusion_dir,"All_models_historical_ratio_scores.csv"),row.names=FALSE,na="")
  utils::write.csv(held,file.path(exclusion_dir,"All_models_historical_transfer_scores.csv"),row.names=FALSE,na="")
  write(scores,"Ellipsoids/Ellipsoid_centres_covariances_and_scores.csv")
  write(held,"Ellipsoids/Held_out_transfer_scores.csv")
  if(any(!held$Admissible)) warning("Historical transfer diagnostics include ",sum(!held$Admissible),
    " ratio triplets outside the requested bounds; see Held_out_transfer_scores.csv.",call.=FALSE)
  write(fits$years,"Ellipsoids/Common_seasons.csv")
  write(fits$transfer$coefficients,"Ellipsoids/Early_transfer_coefficients.csv")
  write(historical$full3d_theory_surfaces(),"Ellipsoids/Population_3D_family_surfaces.csv")
  message("Computing annual minima, model-calendar precipitation totals and rolling corrected flows.")
  annual <- model$goat_future_inputs(root)
  goat_assert_members(annual$annual,goat_archive_models())
  annual$archive_annual<-annual$annual; annual$archive_index<-annual$index
  utils::write.csv(annual$archive_index,file.path(exclusion_dir,"Original_nine_model_manifest.csv"),row.names=FALSE)
  utils::write.csv(annual$archive_annual,file.path(exclusion_dir,"All_models_annual_source_values.csv"),row.names=FALSE,na="")
  # All original members remain in these historical evaluation tables.
  # The production membership decision is written only after the later gate.
  goat_assert_members(annual$annual,goat_archive_models())
  goat_assert_members(annual$index,goat_archive_models())
  write(annual$index,"Future/Matched_model_runs.csv")
  write(annual$annual,"Future/Future_annual_source_values.csv")
  write(data.frame(Ratio=c("LCV","Lskewness","Lkurtosis"),Multiplier=annual$coef,
       TrainingYears=paste(annual$shape$Year,collapse=" "),
       SelectionYears=paste(goat_tau_state$fits[["5"]]$test_years,collapse=" "),
       Transfer="Regularized anchored difference",IndependentValidation=FALSE,
       FitGoatLMRatioIssue=annual$shape_Goat_issue,FitPrecipLMRatioIssue=annual$shape_Precip_issue),"Future/Future_precip_shape_coefficients.csv")
  write(data.frame(Year=annual$common,Period=ifelse(annual$common %in% annual$train,"Fit","Held out")),"Future/QDM_training_years.csv")
  write(focus_qdm_l1_windows(annual),"Future/QDM_L1_windows.csv")
  invisible(annual)
}

# Reproduce the manuscript's Esri World Imagery background in the same CRS as
# the published routed network. Cache the image bytes with the returned bounds.
focus_satellite <- function(ext, width, name, cache) {
  height <- max(100L, round(width * diff(ext[3:4]) / diff(ext[1:2])))
  query_bounds <- round(ext[c(1, 3, 2, 4)], 1)
  token <- paste(c(name, query_bounds, width, height), collapse = "_")
  cache_file <- file.path(cache, paste0("World_Imagery_", token, ".rds"))
  valid <- function(x) {
    is.list(x) && identical(x$epsg, 3005L) && length(x$extent) == 4L &&
      all(is.finite(x$extent)) && is.raw(x$bytes) && length(x$bytes) > 512L &&
      identical(as.integer(head(x$bytes, 8L)), c(137L,80L,78L,71L,13L,10L,26L,10L))
  }
  img <- if (file.exists(cache_file)) tryCatch(readRDS(cache_file), error = function(e) NULL)
  if (!valid(img)) {
    if (!isTRUE(getOption("goat.downloader_mode",FALSE)))
      stop("Missing cached satellite image ",basename(cache_file),
           ". Run Rscript Downloader.R first.",call.=FALSE)
    size <- paste(width, height, sep = ",")
    parameters <- c(bbox = paste(format(query_bounds, scientific = FALSE, trim = TRUE, digits = 13), collapse = ","),
                    bboxSR = "3005", imageSR = "3005", size = size, format = "png24",
                    transparent = "false", f = "json")
    qs <- paste(names(parameters), vapply(parameters, utils::URLencode, "", reserved = TRUE), sep = "=", collapse = "&")
    hosts <- c("server.arcgisonline.com", "services.arcgisonline.com")
    tmp_json <- tempfile("world-meta-", tmpdir = cache)
    tmp_png <- tempfile("world-rgb-", tmpdir = cache)
    tmp_rds <- tempfile("world-cache-", tmpdir = cache)
    on.exit(unlink(c(tmp_json, tmp_png, tmp_rds)), add = TRUE)
    messages <- character()
    old_options <- options(timeout = max(120, getOption("timeout")))
    on.exit(options(old_options), add = TRUE)
    for (host in hosts) {
      url <- paste0("https://", host, "/ArcGIS/rest/services/World_Imagery/MapServer/export?", qs)
      img <- tryCatch({
        utils::download.file(url, tmp_json, mode = "wb", quiet = TRUE)
        ans <- jsonlite::fromJSON(tmp_json)
        bb <- ans$extent
        wkid <- if (!is.null(bb$spatialReference$latestWkid)) bb$spatialReference$latestWkid else bb$spatialReference$wkid
        corners <- unname(c(bb$xmin, bb$xmax, bb$ymin, bb$ymax))
        if (length(wkid) != 1L || wkid != 3005L || length(corners) != 4L ||
            length(ans$href) != 1L || ans$width != width || ans$height != height ||
            !all(is.finite(corners)) || max(abs(ext - corners)) > 2 * diff(ext[1:2])/width) {
          stop("Unexpected World Imagery extent, pixel dimensions or coordinate system.")
        }
        utils::download.file(sub("^http:", "https:", ans$href), tmp_png, mode = "wb", quiet = TRUE)
        bytes <- readBin(tmp_png, "raw", n = file.info(tmp_png)$size)
        preview <- png::readPNG(bytes, native = TRUE)
        stopifnot(identical(dim(preview), as.integer(c(height, width))))
        list(epsg = 3005L, extent = corners, bytes = bytes, request = url,
             source = "Esri World Imagery", retrieved = as.character(Sys.Date()),
             md5 = unname(tools::md5sum(tmp_png)), width = width, height = height)
      }, error = function(e) {
        messages <<- c(messages, conditionMessage(e)); NULL
      })
      if (valid(img)) break
    }
    if (!valid(img)) stop("Could not retrieve the Esri satellite imagery for panel ", name, ". ", paste(messages, collapse = " / "))
    saveRDS(img, tmp_rds, compress = FALSE)
    if (!file.rename(tmp_rds, cache_file)) stop("Could not publish the cached Esri image.")
  }
  img$raster <- png::readPNG(img$bytes, native = TRUE)
  img$bytes <- NULL
  img
}

# Pointwise 95% bootstrap percentile intervals for mean monthly discharge,
# based on paired calendar-year resampling shared by both series.
focus_monthly_hydrograph <- function(z, B = GOAT_RESAMPLES, seed = 2680444L) {
  z <- z[is.finite(z$Flow) & is.finite(z$VIC), ]
  z$Year <- as.integer(substr(z$Date, 1, 4))
  z$Month <- as.integer(substr(z$Date, 6, 7))
  years <- sort(unique(z$Year))
  ny <- length(years)
  whole_years <- factor(z$Year, levels = years)
  months <- factor(z$Month, levels = 1:12)
  ns <- unclass(table(whole_years, months))
  sum_month <- function(x) {
    totals <- tapply(x, list(whole_years, months), sum)
    totals[is.na(totals)] <- 0
    totals
  }
  totals <- list(Measured = sum_month(z$Flow), Weather = sum_month(z$VIC))
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (is.null(old_seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  } else assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  weights <- t(stats::rmultinom(B, size = ny, prob = rep(1/ny, ny)))
  num_dates <- weights %*% ns
  result <- data.frame(Month = 1:12, BootstrapDraws = B, PairedDays = as.integer(colSums(ns)),
                       YearsWithData = as.integer(colSums(ns > 0)))
  for (series in names(totals)) {
    boot_mean <- (weights %*% totals[[series]]) / num_dates
    quant <- apply(boot_mean, 2L, stats::quantile, probs = c(.025, .975), na.rm = TRUE, names = FALSE)
    result[[series]] <- as.numeric(colSums(totals[[series]]) / colSums(ns))
    result[[paste0(series, "Lo")]] <- quant[1L, ]
    result[[paste0(series, "Hi")]] <- quant[2L, ]
  }
  result$CalendarYearsWithData <- vapply(1:12, function(i) {
    paste(years[ns[, i] > 0], collapse = ", ")
  }, "")
  result
}

# Both archives supply regular geographical cell centres. Build the boundary
# halfway to neighbouring centres in the original longitude/latitude coordinates
# before transforming the boundary into the map's BC Albers projection.
focus_map_climate_cells <- function(input_root, meta, weather, table_dir) {
  archive <- file.path(input_root,"Goat_CMIP6_Inputs")
  mf <- utils::read.csv(file.path(archive,"Climate","Climate_manifest.csv"),stringsAsFactors=FALSE)
  geometry_fields <- c("GridLongitude","GridLatitude","GridLongitudeStep","GridLatitudeStep",
                       "GridLongitudeOrigin","GridLatitudeOrigin")
  cell <- unique(mf[geometry_fields])
  stopifnot(nrow(cell)==1L,length(unique(mf$Model))==9L,
            setequal(unique(mf$Scenario),c("ssp245","ssp585")),
            all(is.finite(as.matrix(cell))),cell$GridLongitudeStep>0,cell$GridLatitudeStep>0,
            abs(cell$GridLongitude-meta$ClimateGridLongitude)<1e-7,
            abs(cell$GridLatitude-meta$ClimateGridLatitude)<1e-7)
  xy_station <- c(meta$ClimateStationLongitude,meta$ClimateStationLatitude)
  can_step <- c(cell$GridLongitudeStep,cell$GridLatitudeStep)
  can_origin <- c(cell$GridLongitudeOrigin,cell$GridLatitudeOrigin)
  can_center <- c(cell$GridLongitude,cell$GridLatitude)
  stopifnot(max(abs(can_origin+round((xy_station-can_origin)/can_step)*can_step-can_center))<1e-6)
  can <- c(can_center[1]+c(-1,1)*can_step[1]/2,can_center[2]+c(-1,1)*can_step[2]/2)
  axes_file <- file.path(input_root,"Historical_Flow_Inputs","PNWNAmet_precip","axes.txt")
  lines <- readLines(axes_file,warn=FALSE)
  stopifnot(length(lines)==4L,identical(trimws(lines[c(1,3)]),c("lat","lon")))
  parse_axis <- function(line) scan(text=gsub("\\[|\\]","",line),sep=",",quiet=TRUE)
  lat <- parse_axis(lines[2L]);lon <- parse_axis(lines[4L])
  i <- as.integer(weather$ZeroBasedLongitudeIndex)+1L
  j <- as.integer(weather$ZeroBasedLatitudeIndex)+1L
  stopifnot(all(diff(lon)>0),all(diff(lat)<0),i>1L,i<length(lon),j>1L,j<length(lat),
            which.min(abs(lon-xy_station[1L]))==i,which.min(abs(lat-xy_station[2L]))==j,
            abs(lon[i]-weather$GridLongitude)<1e-8,abs(lat[j]-weather$GridLatitude)<1e-8)
  middle <- function(axis,k)sort((axis[k]+axis[k+c(-1L,1L)])/2)
  pnw <- c(middle(lon,i),middle(lat,j))
  boxes <- list("CanDCS-M6"=can,"PNWNAmet"=pnw)
  # Sample meridians and parallels at sixteen equal increments per
  # edge. Thus Albers receives the curved geographic edges as well as corners.
  rings <- lapply(boxes,function(bb){
    u <- seq(0,1,length.out=17L)[-17L]
    corners <- rbind(bb[c(1L,3L)],bb[c(2L,3L)],bb[c(2L,4L)],bb[c(1L,4L)],bb[c(1L,3L)])
    parts <- lapply(1:4,function(k)matrix(corners[k,],nrow=length(u),ncol=2,byrow=TRUE)+
                                         u %o% (corners[k+1L,]-corners[k,]))
    rbind(do.call(rbind,parts),corners[1L,])
  })
  source_url <- c(mf$GridMetadataURL[1L],
                 paste0(sub("\\.nc\\?.*$","",weather$SourceURL),".ascii?lat,lon"))
  geog <- sf::st_sfc(lapply(rings,function(r)sf::st_polygon(list(unname(r)))),crs=4326)
  polys <- sf::st_sf(Product=names(boxes),geometry=sf::st_transform(geog,3005))
  station <- sf::st_transform(sf::st_sfc(sf::st_point(xy_station),crs=4326),3005)
  contains <- as.logical(sf::st_within(station,polys,sparse=FALSE)[1L,])
  station_to_edge <- as.numeric(sf::st_distance(station,sf::st_boundary(sf::st_geometry(polys))))
  stopifnot(all(contains),all(station_to_edge>0),all(sf::st_is_valid(polys)))
  corner_tag <- rep("",65L);corner_tag[c(1,17,33,49,65)]<-c("SW","SE","NE","NW","SW")
  audit <- lapply(1:2,function(k){
    lonlat<-rings[[k]];xy<-sf::st_coordinates(polys[k,])[,1:2,drop=FALSE]
    bb<-boxes[[k]]
    data.frame(Product=names(boxes)[k],Vertex=seq_len(nrow(lonlat)),Corner=corner_tag,
      Longitude=lonlat[,1],Latitude=lonlat[,2],EastingEPSG3005_m=xy[,1],NorthingEPSG3005_m=xy[,2],
      West=bb[1],East=bb[2],South=bb[3],North=bb[4],CentreLongitude=mean(bb[1:2]),CentreLatitude=mean(bb[3:4]),
      StationID=weather$Station,StationLongitude=xy_station[1],StationLatitude=xy_station[2],
      StationInside=contains[k],StationToNearestEdge_m=station_to_edge[k],
      Boundary="Halfway between grid longitude and latitude centres",GridMetadataURL=source_url[k])
  })
  utils::write.csv(do.call(rbind,audit),file.path(table_dir,"Climate_cell_footprint_vertices.csv"),row.names=FALSE)
  polys
}

focus_map <- function(input_root, data_dir = NULL, out_pdf,
                      table_dir = file.path(dirname(out_pdf), "Map_data")) {
  for (pkg in c("sf", "png", "jsonlite")) if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg, " to produce the study map.")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(input_root, "Goat_CMIP6_Inputs")
  meta <- unique(utils::read.csv(file.path(archive, "matched_runs.csv"))[
    c("ClimateStationLongitude", "ClimateStationLatitude", "ClimateGridLongitude", "ClimateGridLatitude", "FlowReach")])
  stopifnot(nrow(meta) == 1L, meta$FlowReach == 5025197)
  cache <- file.path(input_root, "Hydrofabric")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  zipfile <- file.path(cache, "CLRH_08NH004.zip")
  source_url <- "https://hydrology.uwaterloo.ca/CLRH/data/08NH004.zip"
  layers <- c("CanHydroFabric_Watersheds", "finalcat_info_v1-1", "finalcat_info_riv_v1-1", "poi_v1-1")
  members <- as.vector(outer(layers, c(".dbf", ".shp", ".shx", ".prj"), paste0))
  valid_zip <- function(p) file.exists(p) && isTRUE(tryCatch(all(members %in% utils::unzip(p, list = TRUE)$Name), error = function(e) FALSE))
  if (!valid_zip(zipfile)) {
    if (!isTRUE(getOption("goat.downloader_mode",FALSE)))
      stop("Missing/invalid hydrofabric cache ",zipfile,
           ". Run Rscript Downloader.R first.",call.=FALSE)
    tmp <- tempfile("hydrofabric-", tmpdir = cache, fileext = ".zip")
    on.exit(unlink(tmp), add = TRUE)
    utils::download.file(source_url, tmp, mode = "wb", quiet = TRUE)
    if (!valid_zip(tmp) || !file.rename(tmp, zipfile)) stop("Could not load the CLRH upstream network.")
  }
  unpack <- tempfile("goat-shp-")
  dir.create(unpack)
  on.exit(unlink(unpack, recursive = TRUE), add = TRUE)
  utils::unzip(zipfile, files = members, exdir = unpack)
  read_layer <- function(n) sf::st_transform(sf::st_read(file.path(unpack, paste0(n, ".shp")), quiet = TRUE), 3005)
  basin <- read_layer(layers[1L]); units <- read_layer(layers[2L]); reaches <- read_layer(layers[3L]); poi <- read_layer(layers[4L])
  g <- which(poi$Obs_NM == "08NH004"); a <- which(poi$Obs_NM == "08NH084")
  stopifnot(length(g) == 1L, length(a) == 1L, poi$SubId[g] == meta$FlowReach, !anyDuplicated(units$SubId))
  downstream <- setNames(units$DowSubId, units$SubId)
  steps <- function(id) {
    visited <- numeric()
    while (id != meta$FlowReach) {
      if (!as.character(id) %in% names(downstream) || id %in% visited) stop("Disconnected upstream reach.")
      visited <- c(visited, id)
      id <- unname(downstream[as.character(id)])
    }
    length(visited)
  }
  depth <- vapply(units$SubId, steps, integer(1))
  utils::write.csv(data.frame(SubId = units$SubId, Downstream = units$DowSubId,
      LinksToOutlet = depth, LocalArea_km2 = units$BasArea / 1e6), file.path(table_dir, "CLRH_upstream_paths.csv"), row.names = FALSE)
  weather_cell_file <- file.path(data_dir, "Ellipsoids", "PNWNAmet_precipitation_source.csv")
  if (length(weather_cell_file) != 1L || !file.exists(weather_cell_file))
    stop("Build the PNWNAmet precipitation download and source table before drawing the map.")
  weather_cell <- utils::read.csv(weather_cell_file)
  stopifnot(nrow(weather_cell) == 1L, weather_cell$Product == "PCIC PNWNAmet",
            weather_cell$Station == 1142160, is.finite(weather_cell$GridLongitude),
            is.finite(weather_cell$GridLatitude),
            abs(weather_cell$StationLongitude - meta$ClimateStationLongitude) < 1e-7,
            abs(weather_cell$StationLatitude - meta$ClimateStationLatitude) < 1e-7)
  cells <- focus_map_climate_cells(input_root,meta,weather_cell,table_dir)
  stations <- sf::st_as_sf(data.frame(x = c(meta$ClimateStationLongitude, meta$ClimateGridLongitude, weather_cell$GridLongitude),
    y = c(meta$ClimateStationLatitude, meta$ClimateGridLatitude, weather_cell$GridLatitude)), coords = c("x", "y"), crs = 4326)
  coord <- rbind(sf::st_coordinates(poi[c(g, a), ])[, 1:2], sf::st_coordinates(sf::st_transform(stations, 3005))[, 1:2])
  obs <- utils::read.csv(file.path(input_root, "Fresh_Observations", "daily_08NH004.csv"))
  weather <- utils::read.csv(file.path(archive, "Flow", "streamflow_reference.csv.gz"))
  w <- weather[weather$Model == "PNWNAmet" & weather$Scenario == "historical", c("Date", "Flow")]
  stopifnot(nrow(w) > 0, !anyDuplicated(w$Date), !anyDuplicated(obs$Date))
  names(w)[2L] <- "VIC"
  z <- merge(obs[c("Date", "Flow")], w, by = "Date")
  z <- z[z$Date >= "1950-01-01" & z$Date <= "1994-12-31" & is.finite(z$Flow) & is.finite(z$VIC), ]
  stopifnot(nrow(z) > 2000L, all(z$Flow >= 0), all(z$VIC >= 0))
  m <- focus_monthly_hydrograph(z)
  paired_years <- sort(unique(as.integer(substr(z$Date,1,4))))
  year_runs <- split(paired_years,cumsum(c(TRUE,diff(paired_years)>1L)))
  paired_ranges <- paste(vapply(year_runs,function(y) {
    if(length(y)==1L)as.character(y) else paste0(y[1],"–",tail(y,1L))
  },""),collapse=", ")
  utils::write.csv(m, file.path(table_dir, "Monthly_hydrograph_and_CIs.csv"), row.names = FALSE)
  utils::write.csv(data.frame(Source = source_url, MD5 = unname(tools::md5sum(zipfile)), Goat = poi$Obs_NM[g], Arrow = poi$Obs_NM[a],
    Reach = poi$SubId[g], Catchments = nrow(units), Area_km2 = sum(units$BasArea)/1e6, MatchedDays = nrow(z), First = min(z$Date),
    Last = max(z$Date), Block = "calendar year, common paired daily data",
    BandMethod = "Pointwise 95% bootstrap percentile intervals for monthly means",
    BootstrapDraws = GOAT_RESAMPLES,
    MeanMethod = "Arithmetic mean monthly discharge",
    CalendarYearBlocks = length(paired_years), PairedYearRanges = paired_ranges),
    file.path(table_dir, "Map_sources_and_hydrograph_method.csv"), row.names = FALSE)

  ink <- "#202020"; weather_col <- "#32678A"; measured_col <- "#262626"
  if (capabilities("cairo")) grDevices::cairo_pdf(out_pdf, width = 12.7, height = 8.35) else grDevices::pdf(out_pdf, width = 12.7, height = 8.35, useDingbats = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(c(2, 1, 2, 3), 2, 2, byrow = TRUE), widths = c(1.08, 1), heights = c(1.06, .94))
  graphics::par(oma = c(3.0, .4, 4.0, .5), mar = c(1.5, .8, 2.0, .8), family = "sans",
    fg = ink, col.lab = ink, col.axis = ink, xaxs = "i", yaxs = "i")
  ink_rgb <- "#202020"
  # Shared map symbols: draw these at the real station/grid coordinates and
  # repeat the same symbols in the external map legend, not over the imagery.
  sh <- c(23, 24, 21, 22, 25)
  cols <- c("#FFAA37", "#EB9DDC", "#FF6869", "#38D6D6", "#F9F487")
  edge_col <- c("#53EEEE", "#FFF180")
  # Keep the original device and layout until both imagery extents are computed.
  # Apply the paper font to individual annotations, not to the map geometry.
  map_font <- paper_font()
  # On a variable photographic background, a white halo makes labels, rivers
  # and the scale readable without changing the underlying RGB.
  contrast_text <- function(x, y, s, cex = .8, adj = .5, font = 1L) {
    hx <- graphics::xinch(.011); hy <- graphics::yinch(.011)
    for (th in seq(0, 2*pi, length.out = 9L)[-9L]) graphics::text(x + hx*cos(th), y + hy*sin(th), s, cex = cex, adj = adj, col = "black", font = font, family = map_font)
    graphics::text(x, y, s, cex = cex, adj = adj, col = "white", font = font, family = map_font)
  }
  line_pair <- function(x0, y0, x1, y1, width) {
    graphics::segments(x0, y0, x1, y1, lwd = width + 1.8, col = "#18282B")
    graphics::segments(x0, y0, x1, y1, lwd = width, col = "white")
  }
  img_meta <- list()
  geo_panel <- function(xs, ys, inset, box_extent = NULL) {
    graphics::plot.new()
    graphics::plot.window(xs, ys, asp = 1)
    bounds <- graphics::par("usr")
    tag <- if (inset) "inset" else "watershed"
    im <- focus_satellite(bounds, if (inset) 1100L else 1300L, tag, cache)
    e <- im$extent
    graphics::rasterImage(im$raster, e[1], e[3], e[2], e[4], interpolate = TRUE)
    if(inset) {
      # Satellite texture remains visible inside both cells. A dark underlay
      # preserves the coloured boundary strokes over snow, forests and fields.
      for(k in 1:2){
        foot<-sf::st_geometry(cells[k,])
        plot(foot,add=TRUE,col=grDevices::adjustcolor(edge_col[k],alpha.f=.15),border=NA)
      }
      # Their eastern meridians nearly coincide. Draw the halos first so
      # the solid cyan edge is visible in the gaps in the yellow dashes.
      plot(sf::st_geometry(cells),add=TRUE,col=NA,border="#253738",lwd=2.8,lty=1)
      for(k in 1:2){
        foot<-sf::st_geometry(cells[k,])
        plot(foot,add=TRUE,col=NA,border=edge_col[k],lwd=if(k==1L)1.9 else 1.65,lty=if(k==1L)1 else "64")
      }
    }
    ii <- if (inset) seq_len(nrow(reaches)) else which(reaches$Strahler >= 2)
    sr <- reaches$Strahler[ii]
    plot(sf::st_geometry(reaches[ii, ]), add = TRUE, col = "#4BBBE6", lwd = .30 + .20*sr)
    plot(sf::st_geometry(basin), add = TRUE, col = NA, border = "#384249", lwd = 2.35)
    plot(sf::st_geometry(basin), add = TRUE, col = NA, border = "white", lwd = 1.12)
    if (!is.null(box_extent)) {
      graphics::rect(box_extent[1], box_extent[3], box_extent[2], box_extent[4], border = "#24292B", lwd = 1.8)
      graphics::rect(box_extent[1], box_extent[3], box_extent[2], box_extent[4], border = "#FFF2BA", lty = 2, lwd = 1.15)
    }
    for (i in seq_len(nrow(coord))) graphics::points(coord[i, 1], coord[i, 2], pch = sh[i], bg = cols[i], col = "#18262A", cex = if (inset) 1.38 else .98, lwd = .9)
    wd <- diff(bounds[1:2]); ht <- diff(bounds[3:4])
    # No station-name annotations on the imagery. The common map legend
    # identifies all station and climate-grid symbols.
    dist <- if (inset) 2000 else 10000
    lx <- bounds[1] + wd*.055; ly <- bounds[3] + ht*(if (inset) .073 else .047)
    line_pair(lx, ly, lx+dist, ly, 1.9)
    contrast_text(lx+dist/2, ly+.033*ht, paste(dist/1000, "km"), cex = .72)
    nx <- bounds[2]-.055*wd; by <- bounds[4]-.16*ht; ty <- bounds[4]-.072*ht
    graphics::arrows(nx, by, nx, ty, length = .072, col = "black", lwd = 2.7)
    graphics::arrows(nx, by, nx, ty, length = .072, col = "white", lwd = 1.15)
    contrast_text(nx, bounds[4]-.045*ht, "N", font = 2L, cex = .77)
    graphics::box(col = "#A5B3B2", lwd = .7)
    title <- if (inset) "(b)  Gauges and climate grids" else "(a)  Goat River watershed"
    graphics::title(title, adj = 0, col.main = ink, cex.main = 1.10, line = .60, family=map_font)
    img_meta[[tag]] <<- data.frame(Panel = tag, Source = im$source, ExportRequest = im$request,
      Retrieved = im$retrieved, EPSG = im$epsg, Xmin = e[1], Xmax = e[2], Ymin = e[3], Ymax = e[4],
      PixelWidth = im$width, PixelHeight = im$height, MD5 = im$md5)
    bounds
  }
  bb <- sf::st_bbox(cells)
  zoom <- geo_panel(range(c(bb[c("xmin","xmax")],coord[,1]))+c(-1900,2000),
                    range(c(bb[c("ymin","ymax")],coord[,2]))+c(-1350,1700),TRUE)
  stopifnot(bb["xmin"]>zoom[1],bb["xmax"]<zoom[2],bb["ymin"]>zoom[3],bb["ymax"]<zoom[4])
  b <- sf::st_bbox(basin)
  geo_panel(range(c(b[c("xmin","xmax")],coord[,1],zoom[1:2]))+c(-2300,1800),
            range(c(b[c("ymin","ymax")],coord[,2],zoom[3:4]))+c(-1100,1400),FALSE,zoom)
  graphics::par(mar = c(3.05, 4.4, 2.0, .80), mgp = c(2.5, .63, 0), tcl = -.26, family=map_font)
  ycap <- max(20, ceiling(max(m$MeasuredHi, m$WeatherHi, na.rm = TRUE)/20)*20)
  graphics::plot(m$Month, m$Measured, type = "n", xlim = c(.8,12.2), ylim = c(0,ycap),
    ylab = expression(paste("Discharge (",m^3,"/s)")), xlab = "", xaxt = "n", bty = "l", las = 1)
  graphics::abline(h = graphics::axTicks(2), lwd = .4, col = "#E6E6E6")
  # Show mean monthly discharge with pointwise 95% bootstrap percentile intervals.
  for (which in c("Measured", "Weather")) {
    fill <- if (which == "Weather")
      grDevices::adjustcolor(weather_col, alpha.f = .17) else
      grDevices::adjustcolor("#66727B", alpha.f = .17)
    graphics::polygon(c(m$Month, rev(m$Month)),
      c(m[[paste0(which,"Lo")]], rev(m[[paste0(which,"Hi")]])),
      border = NA, col = fill)
  }
  graphics::lines(m$Month, m$Measured, col = measured_col, lwd = 1.65)
  graphics::lines(m$Month, m$Weather, col = weather_col, lwd = 1.65, lty = 2)
  graphics::axis(1, 1:12, month.abb, cex.axis = .68, las = 1)
  # The hydrograph is a raw monthly comparison, not a QDM low-flow series.
  graphics::legend("topright",c("Measured Goat", "PNWNAmet VIC (raw)", "95% bootstrap interval"),
    col=c(measured_col,weather_col,"#D0D4D8"),lty=c(1,2,0),lwd=c(1.8,1.8,1),
    pch=c(NA_integer_,NA_integer_,15L),pt.cex=1.5,text.col=ink,cex=.76,bty="n",
    inset=c(.014,.012),seg.len=1.8,x.intersp=.55,y.intersp=1.02)
  graphics::title("(c)  Mean monthly discharge", adj = 0, cex.main = 1.06, col.main = ink, line = .48)
  # Use the existing outer bottom margin for the shared cartographic legend.
  # Device coordinates converted to the current user coordinates let the key
  # span both map panels without changing a single geographic plot extent.
  old_clip <- graphics::par(xpd=NA)
  X <- function(x) graphics::grconvertX(x,from="ndc",to="user")
  Y <- function(y) graphics::grconvertY(y,from="ndc",to="user")
  map_key <- function(x,y,label,kind,i=NA_integer_) {
    x0<-X(x);x1<-X(x+.036);xm<-X(x+.018);ym<-Y(y)
    if(kind=="point") {
      graphics::points(xm,ym,pch=sh[i],bg=cols[i],col="#18262A",cex=1.12,lwd=.8)
    } else if(kind=="boundary") {
      graphics::segments(x0,ym,x1,ym,col="#384249",lwd=2.35)
      graphics::segments(x0,ym,x1,ym,col="white",lwd=1.12)
    } else if(kind=="stream") {
      graphics::segments(x0,ym,x1,ym,col="#4BBBE6",lwd=1.35)
    } else if(kind=="cell") {
      # Dark backing matches the contrast of the footprints on satellite RGB.
      graphics::rect(x0,Y(y-.009),x1,Y(y+.009),col="#354347",border=NA)
      graphics::rect(x0,Y(y-.009),x1,Y(y+.009),
        col=grDevices::adjustcolor(edge_col[i],alpha.f=.15),border=edge_col[i],
        lwd=if(i==1L)1.9 else 1.65,lty=if(i==1L)1 else "64")
      graphics::points(xm,ym,pch=sh[3L+i],bg=cols[3L+i],col="#18262A",cex=.8,lwd=.7)
    } else if(kind=="inset") {
      graphics::rect(x0,Y(y-.009),x1,Y(y+.009),col="#354347",border="#24292B",lwd=1.8)
      graphics::rect(x0,Y(y-.009),x1,Y(y+.009),col=NA,border="#FFF2BA",lty=2,lwd=1.15)
    }
    graphics::text(X(x+.044),ym,label,adj=c(0,.5),cex=.85,col=ink,family=map_font)
  }
  map_key(.025,.051,"Goat gauge / VIC outlet (08NH004)","point",1L)
  map_key(.275,.051,"Arrow Creek gauge (08NH084)","point",2L)
  map_key(.525,.051,"Creston climate station (1142160)","point",3L)
  map_key(.775,.051,"Watershed boundary","boundary")
  map_key(.025,.022,"CanDCS-M6 cell and centre","cell",1L)
  map_key(.275,.022,"PNWNAmet cell and centre","cell",2L)
  map_key(.525,.022,"Stream network","stream")
  map_key(.775,.022,"Inset extent","inset")
  graphics::par(old_clip)
  # Keep the full source attribution with the figure in a separate caption file.
  writeLines("Esri World Imagery © Esri, Vantor, Earthstar Geographics and the GIS User Community. Boundary and streams: Canadian Lake–River Hydrofabric v1.1.",
    file.path(dirname(out_pdf),"01_Watershed_and_hydrograph_attribution.txt"),useBytes=TRUE)
  utils::write.csv(do.call(rbind, img_meta), file.path(table_dir, "Map_satellite_imagery_sources.csv"), row.names = FALSE)
  invisible(out_pdf)
}

# Confidence ellipsoids use a shared material, silhouette and centre symbol in
# every manuscript figure. Archive labels control the model centre symbol.
orb_style <- function(roles, models=rep("",length(roles)), scenarios=rep("",length(roles))) {
  reference <- data.frame(
    role=c("observed","baseline","weather","transfer","model"),
    fill=c("#292929","#8C645B","#A27A36","#3B7295",NA_character_),
    ink=c("#202020","#8A493D","#99651D","#245780",NA_character_),
    pch=c(23L,22L,24L,21L,16L),
    rim_alpha=c(.92,.78,.78,.78,.46),
    rim_lwd=c(1.53,1.10,1.10,1.10,.65),
    ring_front_alpha=c(.86,.69,.69,.69,.38),
    ring_back_alpha=c(.35,.28,.28,.28,.15),
    ring_lwd=c(.90,.80,.80,.80,.52),
    marker_cex=c(.87,.79,.79,.79,.43),
    marker_lwd=c(.63,.85,.67,.67,.52),
    stringsAsFactors=FALSE)
  stopifnot(length(models)==length(roles), length(scenarios)==length(roles),
            all(roles %in% reference$role))
  style <- reference[match(roles,reference$role),,drop=FALSE]
  rownames(style) <- NULL
  members <- roles=="model"
  stopifnot(all(models[members] %in% names(focus_trace_palette)),
            all(scenarios[members] %in% c("ssp245","ssp585")))
  style$fill[members] <- unname(focus_trace_palette[models[members]])
  style$ink[members] <- style$fill[members]
  style$ring_ink <- style$ink
  style$lty <- unname(c(observed=1L,baseline=2L,weather=4L,transfer=5L,model=1L)[roles])
  style$rim_lwd <- ifelse(roles=="observed",1.25,ifelse(members,.65,.9))
  style$ring_lwd <- ifelse(members,.48,.72)
  style$ring_front_alpha <- ifelse(members,.64,.95)
  style$ring_back_alpha <- ifelse(members,.35,.55)
  open <- members & scenarios=="ssp585"
  style$pch[open] <- 1L
  style$marker_cex[open] <- .65
  style$marker_bg <- style$ink
  style$marker_col <- style$ink
  early <- roles=="baseline"
  style$marker_bg[early] <- "white"
  style$marker_col[early | members] <- style$ink[early | members]
  style
}

# Coordinates and covariance matrices follow the order L-CV, L-skewness,
# L-kurtosis. The camera projects normalized ratios onto a y-down plane; map
# translates and scales that plane into the plotting coordinates for the panel.
orb_draw <- function(centres,covariances,level,roles,models,scenarios,
                     lower,span,camera,map,w,h,style=NULL) {
  centres <- as.matrix(centres)
  stopifnot(ncol(centres)==3L, nrow(centres)==length(roles),
            length(roles)>0L, length(covariances)==length(roles),
            length(level)==1L, level>0, level<1, all(is.finite(centres)),
            length(lower)==3L, all(is.finite(lower)), length(span)==3L,
            all(is.finite(span)), all(span>0), all(dim(camera)==c(2L,3L)), w>0, h>0)
  if(is.null(style))style <- orb_style(roles,models,scenarios)
  stopifnot(nrow(style)==length(roles))
  cross <- function(x,y)c(x[2]*y[3]-x[3]*y[2], x[3]*y[1]-x[1]*y[3], x[1]*y[2]-x[2]*y[1])
  unit <- function(x)x/sqrt(sum(x*x))
  view <- unit(cross(camera[1,],camera[2,]))
  radius <- sqrt(stats::qchisq(level,df=3))
  angle <- seq(0,2*pi,length.out=100L)
  circle <- cbind(cos(angle),sin(angle))
  regions <- lapply(seq_len(nrow(centres)),function(i) {
    center_normalized <- (centres[i,]-lower)/span
    B <- sweep(radius*t(chol(covariances[[i]])),1,span,"/")
    M <- camera %*% B
    position <- as.numeric(camera %*% center_normalized)
    rim_basis <- qr.Q(qr(t(M)))
    rim <- sweep(circle %*% t(rim_basis) %*% t(M),2,position,"+")
    list(B=B,M=M,position=position,rim=rim)
  })
  # Paper rendering: vector outlines and principal sections, without a shaded raster.
  ordering <- order(match(roles,c("model","baseline","weather","transfer","observed")))
  # Three complete surface sections in the XY, XZ and YZ planes of the
  # unit sphere. The same Cholesky transform that defines the confidence
  # surface maps these circles to their correct ellipses on that surface.
  ring_planes <- list(c(1L,2L),c(1L,3L),c(2L,3L))
  half_turn <- seq(-pi/2,pi/2,length.out=65L)
  for (front in c(FALSE,TRUE)) {
    for (i in ordering) {
      if(style$ring_lwd[i]<=0)next
      region <- regions[[i]]
      # The surface normal at B*u is proportional to B^{-T}*u. Its dot
      # product with the camera direction changes sign at the two joins.
      facing <- solve(region$B,view)
      opacity <- if (front) style$ring_front_alpha[i] else style$ring_back_alpha[i]
      colour <- grDevices::adjustcolor(style$ring_ink[i],alpha.f=opacity)
      for (axes in ring_planes) {
        angle <- atan2(facing[axes[2L]],facing[axes[1L]])+half_turn
        if (!front) angle <- angle+pi
        section <- cbind(cos(angle),sin(angle)) %*% t(region$M[,axes,drop=FALSE])
        xy <- map(sweep(section,2L,region$position,"+"))
        graphics::lines(xy[,1],xy[,2],col=colour,lwd=style$ring_lwd[i],lty=if(front) style$lty[i] else 3)
      }
    }
  }
  for (i in ordering) {
    rim <- map(regions[[i]]$rim)
    colour <- grDevices::adjustcolor(style$ink[i],alpha.f=style$rim_alpha[i])
    graphics::lines(rim[,1],rim[,2],col=colour,lwd=style$rim_lwd[i],lty=style$lty[i])
  }
  for (i in ordering) {
    position <- map(matrix(regions[[i]]$position,nrow=1L))
    graphics::points(position[1],position[2],pch=style$pch[i],bg=style$marker_bg[i],
                     col=style$marker_col[i],cex=style$marker_cex[i],lwd=style$marker_lwd[i])
  }
  invisible(NULL)
}

# The common orthographic frame is expressed in (skewness, CV, kurtosis)
# order. Both historical and observed panels use this exact orientation.
paper_lmr_frame <- function() rbind(c(230,85,0),c(23,-72,-205))

# One unshaded wireframe for all static L-moment ellipsoid panels.
# project() maps normalized (L-CV, L-skewness, L-kurtosis) coordinates
# to the panel. The floor and walls deliberately have no polygon fill.
paper_lmr_box <- function(project) {
  vertices <- rbind(c(0,0,0),c(0,1,0),c(1,0,0),c(1,1,0),
                    c(0,0,1),c(1,0,1),c(1,1,1))
  xy <- project(vertices)
  back <- rbind(c(6L,7L),c(3L,6L),c(4L,7L),c(5L,6L),c(3L,4L),c(1L,3L))
  axes <- rbind(c(1L,2L),c(2L,4L),c(1L,5L))
  draw <- function(edges,col,lwd) {
    graphics::segments(xy[edges[,1L],1L],xy[edges[,1L],2L],
                       xy[edges[,2L],1L],xy[edges[,2L],2L],col=col,lwd=lwd)
  }
  draw(back,"#E2E2E2",.8)
  draw(axes,"#858585",1)
  invisible(NULL)
}

# Common translucent fills for the five population distribution surfaces.
theory_surface_style <- list(
  colours=c(GEV="#963F39", GNO="#755487", GPA="#AA812B", GLO="#3E6F90", PE3="#53783D"),
  alpha=.10
)

# Historical low-flow comparison: pool the GCM ratios within each SSP before
# scoring. Individual members remain visible as faint traces. PNWNAmet is not
# part of either ensemble. Retrospective calibration, not independent validation.
focus_historical_topic <- "Historical regional L-moment agreement and H1 by SSP, with PNWNAmet and stationarity"
focus_historical_caption_note <- paste(
  "Figure 03 compares nominal 95% joint L-moment ratio regions for raw VIC and",
  "regularized precipitation transfer against later observed Goat and the earlier stationary reference.",
  "Thin traces show individual GCMs; thick traces and bars show the equal-weight regional",
  "L-moment ratio estimates separately for the SSP2-4.5 and SSP5-8.5 archives (nine GCMs each).",
  "The PNWNAmet-driven raw VIC and precipitation-transfer estimates are shown separately and excluded from both ensembles.",
  "Covariance is computed after pooling aligned bootstrap draws, retaining",
  "shared anchor and coefficient uncertainty. Only aligned bootstrap draws with every member and the regional average admissible are used.",
  "Historical_RFA_ensemble_scores.csv reports these same scores and accepted and rejected draw counts.",
  "Both SSP archives cover historical forcing during this comparison; they are",
  "not independent experiments. The coefficients were calibrated using later observations.",
  "This is a retrospective comparison, not independent validation. Earlier and climate comparisons",
  "remain in Tables/Historical_validation/Ellipsoids. Panel (f) shows Hosking–Wallis H1 for the nine individual member records/ratio triplets per SSP and method on the same later years (n=21), using lmomRFA::regtst.",
  "PNWNAmet, observed Goat and stationarity do not enter H1. Dashed reference lines are H1=1 and H1=2.",
  "H1 is descriptive in climate-model space because of shared anchors, coefficients, forcing and model dependence; it does not select or weight members. Production uses the same admissible-only covariance policy.")

# Reconstruct the historical transfer bank from the saved coefficients,
# year draws and complete archived annual inputs. The same source-year bootstrap is
# used for raw VIC and transfer; GCMs are resampled separately as in the existing
# historical diagnostics. Shared observed-anchor and beta draws are retained.
focus_historical_rfa <- function(data_dir, raw, scaled, obs, stationary, early, years) {
  fit <- readRDS(file.path(data_dir,"Observed","Regularized_tau_bootstrap.rds"))
  if(!identical(fit$settings$ratio_covariance_policy,GOAT_RATIO_COVARIANCE_POLICY))
    stop("Saved historical calibration uses different admissibility bounds. Run the full current analysis.")
  annual <- utils::read.csv(file.path(dirname(data_dir),"Model_exclusion",
    "All_models_annual_source_values.csv"),stringsAsFactors=FALSE)
  B <- goat_production_resamples(fit$settings$B,"Saved historical bootstrap count")
  goat_production_resamples(fit$settings$candidates,"Saved historical coefficient candidate count")
  stopifnot(B>=4L, nrow(fit$beta_draws)==B, length(fit$beta)==3L,
    all(c("Series","Model","Scenario","Realization","Year","AugSep_mm","RawVIC")%in%names(annual)),
    !anyDuplicated(annual[c("Series","Year")]), setequal(unique(annual$Series),raw$Series))
  ids <- sort(unique(raw$Series))
  beta <- rbind(as.numeric(fit$beta),fit$beta_draws)
  core <- cbind(fit$year_draws$train,fit$year_draws$late)
  stopifnot(nrow(core)==B+1L, all(early%in%c(fit$train_years,fit$test_years)),
    all(years%in%c(fit$train_years,fit$test_years)))
  # Match goat_tau_projection_draw_ledgers: original point, then the shared
  # observed bootstrap years restricted to the earlier historical comparison.
  rows <- lapply(seq_len(B+1L),function(b)if(b==1L)early else core[b,core[b,]%in%early])
  ix0 <- matrix(NA_integer_,nrow=B+1L,ncol=max(lengths(rows)))
  for(b in seq_along(rows))if(length(rows[[b]]))ix0[b,seq_along(rows[[b]])] <- rows[[b]]
  q <- setNames(fit$annual$Goat,fit$annual$Year)
  q0 <- goat_tau_projection_moments(goat_tau_projection_matrix(q,ix0))$tau
  cols <- c("LCV","Lskew","Lkurt")
  covcols <- c("Cov22","Cov23","Cov24","Cov33","Cov34","Cov44")
  centre <- function(row)as.numeric(unlist(row[1,cols],use.names=FALSE))
  covariance <- function(row)matrix(as.numeric(unlist(row[1,c("Cov22","Cov23","Cov24","Cov23","Cov33","Cov34","Cov24","Cov34","Cov44")],use.names=FALSE)),3L,3L)
  same <- function(a,b)isTRUE(all.equal(unname(a),unname(b),tolerance=1e-8,check.attributes=FALSE))
  stopifnot(same(q0[1,],centre(stationary)),same(anchor_cov(q0),covariance(stationary)))
  bank <- list(raw=setNames(vector("list",length(ids)),ids),
               transfer=setNames(vector("list",length(ids)),ids))
  for(j in seq_along(ids)) {
    id <- ids[j]; a <- annual[annual$Series==id,,drop=FALSE]
    rr <- raw[raw$Series==id,,drop=FALSE]; ss <- scaled[scaled$Series==id,,drop=FALSE]
    stopifnot(nrow(rr)==1L,nrow(ss)==1L,all(c(early,years)%in%a$Year),
      all(a$Model==rr$Model),all(a$Scenario==rr$Scenario),all(a$Realization==rr$Realization))
    ix <- anchor_draw_ledgers(list(early=early,late=years),B,fit$settings$seed+10000L+j)
    p <- setNames(a$AugSep_mm,a$Year); v <- setNames(a$RawVIC,a$Year)
    p0 <- goat_tau_projection_moments(goat_tau_projection_matrix(p,ix$early))$tau
    p1 <- goat_tau_projection_moments(goat_tau_projection_matrix(p,ix$late))$tau
    bank$raw[[id]] <- goat_tau_projection_moments(goat_tau_projection_matrix(v,ix$late))$tau
    bank$transfer[[id]] <- q0+beta*(p1-p0)
    # Check against the original historical computation, not merely the plot.
    stopifnot(same(bank$raw[[id]][1,],centre(rr)),
      same(bank$transfer[[id]][1,],centre(ss)),
      same(anchor_cov(bank$transfer[[id]]),covariance(ss)))
  }
  target <- historical$ms_ratio_region(centre(obs),covariance(obs))
  dirs <- historical$ms_hist_regional_directions()
  out <- list(); blocks <- list()
  for(scenario in c("ssp245","ssp585"))for(method in names(bank)) {
    members <- raw$Series[raw$Scenario==scenario]
    M <- length(members);stopifnot(M==length(goat_archive_models()))
    x <- bank[[method]][members]
    pooled <- Reduce(`+`,x)/M
    finite <- Reduce(`&`,lapply(x,function(a)rowSums(is.finite(a))==3L)) & rowSums(is.finite(pooled))==3L
    admiss <- finite & Reduce(`&`,lapply(x,focus_flow_ratio_valid)) & focus_flow_ratio_valid(pooled)
    finite[1L] <- admiss[1L] <- FALSE
    # A draw is retained only when every member and the regional average pass
    # the same population ratio filter. All regional blocks share this mask.
    keep <- admiss
    S <- anchor_cov(pooled,keep)
    region <- historical$ms_ratio_region(pooled[1,],S)
    J <- if(is.null(region))c(NA_real_,NA_real_) else historical$ms_hist_regional_overlap(target,region,dirs)$jaccard
    D <- sqrt(stats::mahalanobis(pooled[1,],target$center,covariance(obs)))
    if(sum(keep)>=4L) {
      # Cross-member covariance blocks on the same event; verify exact
      # covariance-of-the-average identity without assuming independence.
      omega <- stats::cov(do.call(cbind,lapply(x,function(a)a[keep,,drop=FALSE])))
      A <- do.call(cbind,rep(list(diag(3L)/M),M))
      stopifnot(same(S,A%*%omega%*%t(A)))
      for(i in seq_len(M))for(j in seq_len(M)) {
        C <- omega[(3L*i-2L):(3L*i),(3L*j-2L):(3L*j),drop=FALSE]
        blocks[[length(blocks)+1L]] <- data.frame(Scenario=scenario,Method=method,Scope="Admissible",
          Member_i=members[i],Member_j=members[j],Row=rep(2:4,each=3L),Column=rep(2:4,3L),Covariance=as.vector(t(C)))
      }
    }
    row <- raw[1, ,drop=FALSE]
    row$Series <- paste("RFA",scenario,method,sep="_"); row$Model <- "RFA ensemble"
    row$Scenario <- scenario;row$Realization <- "";row$Method <- if(method=="raw")"Raw VIC RFA" else "Tau-scaled RFA"
    row[cols] <- as.list(as.numeric(pooled[1,]));row[covcols] <- as.list(as.numeric(S[cbind(c(1,1,1,2,2,3),c(1,2,3,2,3,3))]))
    row$Admissible <- focus_flow_ratio_valid(pooled[1,]);row$LMRatioIssue <- lm_ratio_issue(pooled[1,])
    row$J50 <- J[1];row$J95 <- J[2];row$D <- D
    row$Scope <- "Admissible";row$Members <- M;row$ValidDraws <- sum(keep);row$RequestedDraws <- B
    row$FiniteDraws <- sum(finite);row$RejectedDraws <- B-sum(keep)
    row$BootstrapRequested <- B;row$BootstrapAdmissible <- sum(keep);row$BootstrapRejected <- B-sum(keep)
    out[[length(out)+1L]] <- row
  }
  result <- do.call(rbind,out)
  stopifnot(nrow(result)==4L,all(result$Scope=="Admissible"),
    all(result$ValidDraws>=4L),all(is.finite(as.matrix(result[c(cols,covcols,"J50","J95","D")]))))
  # Add the stationary reference to the same score table for reproducibility.
  st <- stationary;st$Scope <- "Admissible";st$Members <- NA_integer_
  st$ValidDraws <- sum(focus_flow_ratio_valid(q0[-1,,drop=FALSE]));st$RequestedDraws <- B
  st$FiniteDraws <- sum(rowSums(is.finite(q0[-1,,drop=FALSE]))==3L)
  st$RejectedDraws <- B-st$ValidDraws
  utils::write.csv(rbind(result,st),file.path(data_dir,"Ellipsoids","Historical_RFA_ensemble_scores.csv"),row.names=FALSE,na="")
  utils::write.csv(do.call(rbind,blocks),file.path(data_dir,"Ellipsoids","Historical_RFA_covariance_blocks.csv"),row.names=FALSE,na="")
  result[,names(raw),drop=FALSE]
}


# Historical H1 for the same 21-season later-period comparison. Use the
# existing package routine and the unpooled member ratios, not ensemble means.
# No synthetic annual discharge is invented for transferred L-moment ratios.
focus_historical_h1 <- function(data_dir, raw, scaled, early, years,
                                nsim=NULL, seed=NULL) {
  if(!requireNamespace("lmomRFA",quietly=TRUE) || !requireNamespace("lmom",quietly=TRUE))
    stop("Historical H1 requires lmomRFA and lmom; install.packages('lmomRFA').")
  # For replotting, reuse the completed run's settings when available.
  settings_path <- file.path(dirname(data_dir),"Ensemble_homogeneity","Homogeneity_settings.csv")
  if(file.exists(settings_path)) {
    settings <- utils::read.csv(settings_path,stringsAsFactors=FALSE)
    stopifnot(nrow(settings)==1L)
    if(is.null(nsim))nsim <- settings$Simulations[1L]
    if(is.null(seed))seed <- settings$MasterSeed[1L]
  }
  nsim <- goat_homogeneity_settings(nsim)$nsim
  if(is.null(seed))seed <- focus_flow_settings()$seed
  stopifnot(length(seed)==1L,is.finite(seed),seed==as.integer(seed),seed>0,seed<2147483647,
    length(years)>=4L,all(diff(years)>0),all(diff(early)>0),max(early)<min(years))
  annual <- utils::read.csv(file.path(dirname(data_dir),"Model_exclusion",
    "All_models_annual_source_values.csv"),stringsAsFactors=FALSE)
  observed <- utils::read.csv(file.path(data_dir,"Observed",
    "Annual_observed_and_weather_driven_minima.csv"),stringsAsFactors=FALSE)
  ledger <- utils::read.csv(file.path(data_dir,"Future","QDM_training_years.csv"),stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(annual[c("Series","Year")]),!anyDuplicated(observed$Year),
    !anyDuplicated(ledger$Year),setequal(early,ledger$Year[ledger$Period=="Fit"]),
    setequal(years,ledger$Year[ledger$Period=="Held out"]))
  obs_ref <- observed$Goat[match(early,observed$Year)]
  stopifnot(all(is.finite(obs_ref)),all(obs_ref>0))
  roster <- goat_archive_models()
  goat_assert_members(raw,roster);goat_assert_members(scaled,roster)
  ratios <- c("LCV","Lskew","Lkurt")
  previous_kind <- RNGkind()
  had_seed <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if(had_seed) previous_seed <- get(".Random.seed",.GlobalEnv)
  on.exit({
    do.call(RNGkind,as.list(previous_kind))
    if(had_seed)assign(".Random.seed",previous_seed,.GlobalEnv)
    else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)
  },add=TRUE)
  groups <- members <- list()
  for(scenario in c("ssp245","ssp585")) {
    r <- raw[raw$Scenario==scenario,,drop=FALSE]
    r <- r[match(roster,r$Model),,drop=FALSE]
    t <- scaled[match(r$Series,scaled$Series),,drop=FALSE]
    stopifnot(identical(as.character(r$Model),roster),identical(r$Series,t$Series),
      identical(r$Scenario,t$Scenario),all(r$N==length(years)),all(t$N==length(years)))
    samples <- setNames(vector("list",length(roster)),roster)
    corrected_means <- numeric(length(roster))
    for(i in seq_along(roster)) {
      a <- annual[annual$Series==r$Series[i],,drop=FALSE]
      stopifnot(all(a$Scenario==scenario),all(a$Model==roster[i]),all(a$Realization==r$Realization[i]))
      ref <- a$RawVIC[match(early,a$Year)]
      v <- a$RawVIC[match(years,a$Year)]
      stopifnot(length(v)==length(years),all(is.finite(v)),all(v>=0),
        all(is.finite(ref)),all(ref>=0),diff(range(v))>0)
      samples[[i]] <- v
      # Use the actual chronological QDM L1, as in focus_l1_evaluation_tables.
      # H1 is a normalized ratio statistic, not a test of mean-flow agreement.
      corrected_means[i] <- focus_flow_qdm_batch(matrix(v,nrow=1L),
        matrix(obs_ref,nrow=1L),matrix(ref,nrow=1L))
    }
    stopifnot(all(is.finite(corrected_means)),all(corrected_means>0))
    # Raw VIC uses genuine annual samples; the transfer uses estimated ratios.
    # Same complete year ledger, record lengths and roster for both groups.
    for(method in c("Raw VIC RFA","Tau-scaled RFA")) {
      transferred <- method=="Tau-scaled RFA"
      m <- if(transferred)t else r
      if(transferred && !all(focus_flow_ratio_valid(as.matrix(t[ratios]))))
        stop("Inadmissible historical transfer member; H1 not calculated by dropping members: ",scenario)
      if(transferred) reg_result <- goat_hw_capture(function()lmomRFA::as.regdata(data.frame(
        name=roster,n=rep(length(years),length(roster)),mean=corrected_means,
        t=t$LCV,t_3=t$Lskew,t_4=t$Lkurt,stringsAsFactors=FALSE)))
      else reg_result <- goat_hw_capture(function()lmomRFA::regsamlmu(samples,nmom=4L))
      reg <- reg_result$value
      if(inherits(reg,"goat_hw_error"))stop("Historical regional data error: ",scenario," / ",method,": ",reg$message)
      stopifnot(nrow(reg)==length(roster),ncol(reg)>=6L,
        identical(as.character(reg[[1L]]),roster),all(reg[[2L]]==length(years)),
        all(is.finite(as.matrix(reg[,3:6]))),
        isTRUE(all.equal(unname(as.matrix(reg[,4:6])),unname(as.matrix(m[ratios])),
          tolerance=1e-8,check.attributes=FALSE)))
      # Use the same seed for both scenarios for a given method/endpoint.
      variable <- if(transferred)"Tau_scaled_discharge"else"Raw_VIC_flow"
      group_seed <- goat_hw_group_seed(seed,max(years),variable)
      set.seed(group_seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
      fit <- goat_hw_capture(function()lmomRFA::regtst(reg,nsim=nsim))
      h <- fit$value
      if(inherits(h,"goat_hw_error"))stop("Historical regtst error: ",scenario," / ",method,": ",h$message)
      if(length(h$H)!=3L || any(!is.finite(h$H)) || any(!is.finite(h$vsd)) || any(h$vsd<=0))
        stop("Nonfinite or degenerate historical H statistic: ",scenario," / ",method)
      # H1 is the conventional dispersion of member L-CV. Export H2/H3 and
      # simulation reference parameters for audit, but plot H1 only.
      groups[[length(groups)+1L]] <- data.frame(Scenario=scenario,Method=method,
        N=length(years),First=min(years),Last=max(years),Members=length(roster),
        Years=paste(years,collapse=" "),H1=unname(h$H[1L]),H2=unname(h$H[2L]),H3=unname(h$H[3L]),
        H1Class=if(h$H[1L]<1)"Acceptably homogeneous"else if(h$H[1L]<2)"Possibly heterogeneous"else"Definitely heterogeneous",
        V1=unname(h$vobs[1L]),NullMeanV1=unname(h$vbar[1L]),NullSDV1=unname(h$vsd[1L]),
        RegionalLCV=unname(h$rmom[2L]),RegionalLskew=unname(h$rmom[3L]),RegionalLkurt=unname(h$rmom[4L]),
        NullXi=unname(h$rpara[1L]),NullAlpha=unname(h$rpara[2L]),NullK=unname(h$rpara[3L]),NullH=unname(h$rpara[4L]),
        GLOFallback=isTRUE(unname(h$rpara[4L])==-1),Simulations=nsim,Seed=group_seed,
        lmomRFA=as.character(utils::packageVersion("lmomRFA")),lmom=as.character(utils::packageVersion("lmom")),
        Warnings=paste(unique(c(reg_result$warnings,fit$warnings)),collapse=" | "),
        IndependentValidation=FALSE,stringsAsFactors=FALSE)
      members[[length(members)+1L]] <- data.frame(Scenario=scenario,Method=method,Model=roster,
        Series=r$Series,Realization=r$Realization,N=reg[[2L]],Years=paste(years,collapse=" "),
        L1=reg[[3L]],LCV=reg[[4L]],Lskew=reg[[5L]],Lkurt=reg[[6L]],stringsAsFactors=FALSE)
    }
  }
  out <- do.call(rbind,groups)
  stopifnot(nrow(out)==4L,!anyDuplicated(out[c("Scenario","Method")]),all(out$Members==length(roster)))
  folder <- file.path(data_dir,"Ellipsoids")
  utils::write.csv(out,file.path(folder,"Historical_RFA_H1.csv"),row.names=FALSE,na="")
  utils::write.csv(do.call(rbind,members),file.path(folder,"Historical_RFA_H1_members.csv"),row.names=FALSE,na="")
  writeLines(c("Historical Hosking–Wallis reference diagnostics on the same later years as Figure 03.",
    "Each SSP is a separate nine-GCM statistical region. Raw VIC: regsamlmu(samples,nmom=4); transfer: as.regdata with member QDM L1 and transferred L-moment ratios; both use lmomRFA::regtst.",
    "H1 < 1: acceptably homogeneous; 1 <= H1 < 2: possibly heterogeneous; H1 >= 2: definitely heterogeneous under conventional reference criteria.",
    "H1 concerns dispersion of individual member L-CV, not accuracy against observations. The shared anchor, transfer coefficients, forcing and model genealogy violate independent-region assumptions; H1 is a descriptive reference statistic, not a calibrated test. The comparison is retrospective calibration, not independent validation.",
    "Observed, stationary and PNWNAmet are excluded from H. No H-based filtering or weighting. H2 and H3 are audit outputs only."),
    file.path(folder,"Historical_RFA_H1_methods.txt"))
  print(out[c("Scenario","Method","N","Members","H1","H1Class")],row.names=FALSE)
  out
}

focus_historical_comparison <- function(data_dir,homogeneity_sims=NULL,homogeneity_seed=NULL) {
  folder <- file.path(data_dir,"Ellipsoids")
  read_data <- function(name) utils::read.csv(file.path(folder,name),stringsAsFactors=FALSE)
  history <- read_data("Ellipsoid_centres_covariances_and_scores.csv")
  test <- read_data("Held_out_transfer_scores.csv")
  ledger <- read_data("Common_seasons.csv")
  ids <- goat_archive_models()
  metrics <- c("N","First","Last","LCV","Lskew","Lkurt","Cov22","Cov23","Cov24",
               "Cov33","Cov34","Cov44","J50","J95","D")
  stopifnot(all(c("Method","Model","Scenario","Realization",metrics)%in%names(test)),
            all(c("Comparison","Period","Model","Scenario",metrics)%in%names(history)),
            all(c("Period","Year")%in%names(ledger)))
  pick <- function(method) test[test$Method%in%method,,drop=FALSE]
  obs <- pick("Observed Goat"); stationary <- pick("Stationary Goat")
  raw <- pick("Raw VIC flow"); scaled <- pick("GCM precipitation transfer")
  weather_raw <- pick("PNWNAmet VIC")
  weather_scaled <- pick("PNWNAmet precipitation transfer")
  station_scaled <- pick("Observed precipitation transfer")
  stopifnot(nrow(obs)==1L,nrow(stationary)==1L,nrow(weather_raw)==1L,
            nrow(weather_scaled)==1L,nrow(station_scaled)==1L)
  key <- function(d) paste(d$Model,d$Scenario,d$Realization,sep="|")
  # Pair the same model, SSP archive and realization, not just row order.
  goat_assert_members(raw,ids); goat_assert_members(scaled,ids)
  stopifnot(!anyDuplicated(key(raw)),!anyDuplicated(key(scaled)),setequal(key(raw),key(scaled)))
  raw <- raw[order(match(raw$Model,ids),raw$Scenario),,drop=FALSE]
  scaled <- scaled[match(key(raw),key(scaled)),,drop=FALSE]
  stopifnot(identical(key(raw),key(scaled)))
  # Verify the raw-VIC rows agree with the original later-period audit.
  late_raw <- history[history$Comparison=="Flow_common" & history$Period=="Late",,drop=FALSE]
  ordered <- function(g) g[order(g$Model,g$Scenario),c("Model","Scenario",metrics)]
  if(!isTRUE(all.equal(ordered(late_raw),ordered(rbind(obs,raw,weather_raw)),
                      tolerance=1e-10,check.attributes=FALSE)))
    stop("The later raw VIC estimates differ between the historical comparison tables.")
  groups <- list(rbind(raw,weather_raw,stationary,obs),rbind(scaled,weather_scaled,stationary,obs))
  years <- sort(as.integer(ledger$Year[ledger$Period=="Late"]))
  early <- sort(as.integer(ledger$Year[ledger$Period=="Early"]))
  stopifnot(length(years)==obs$N,!anyDuplicated(years),min(years)==obs$First,
            max(years)==obs$Last,length(early)==stationary$SourceN,
            max(early)<min(years))
  for(g in groups) {
    stopifnot(!anyDuplicated(g[c("Model","Scenario")]),all(is.finite(as.matrix(g[metrics]))),
              all(g$N==obs$N),all(g$First==obs$First),all(g$Last==obs$Last),
              all(g$J50>=0 & g$J50<=100+1e-9),all(g$J95>=0 & g$J95<=100+1e-9),all(g$D>=0))
  }
  pooled <- focus_historical_rfa(data_dir,raw,scaled,obs,stationary,early,years)
  h1 <- focus_historical_h1(data_dir,raw,scaled,early,years,nsim=homogeneity_sims,seed=homogeneity_seed)
  groups <- list(rbind(raw,weather_raw,pooled[pooled$Method=="Raw VIC RFA",],stationary,obs),
                 rbind(scaled,weather_scaled,pooled[pooled$Method=="Tau-scaled RFA",],stationary,obs))
  list(groups=groups,pooled=pooled,h1=h1,stationary=stationary,
       weather_raw=weather_raw,weather_scaled=weather_scaled,ids=ids,years=years,early=early,
       theory=read_data("Population_3D_family_surfaces.csv"))
}

focus_ellipsoids <- function(data_dir,out_pdf,homogeneity_sims=NULL,homogeneity_seed=NULL) {
  result <- focus_historical_comparison(data_dir,homogeneity_sims,homogeneity_seed)
  groups <- result$groups; ids <- result$ids; pooled <- result$pooled
  theory <- result$theory
  family <- theory_surface_style$colours
  scenario_colours <- c(ssp245="#356F91",ssp585="#A9543F")
  weather_colour <- "#4A7955"
  colours <- c(ink="#2C2C2C",dim="#616161")
  series <- c("LCV","Lskew","Lkurt")
  covariance <- function(a) matrix(as.numeric(unlist(a[1,c("Cov22","Cov23","Cov24","Cov23","Cov33","Cov34","Cov24","Cov34","Cov44")],use.names=FALSE)),3,3)
  page_width <- 1400; page_height <- 1090
  paper_pdf(out_pdf,width=page_width/100,height=page_height/100)
  on.exit(grDevices::dev.off(),add=TRUE)
  # Shared 95% extent, camera, scales, observed region and stationary region.
  all <- do.call(rbind,lapply(groups,function(g)g[c(series,"Cov22","Cov33","Cov44")]))
  means <- as.matrix(all[series])
  delta <- sqrt(stats::qchisq(.95,3)*as.matrix(all[c("Cov22","Cov33","Cov44")]))
  low <- apply(means-delta,2,min); high <- apply(means+delta,2,max)
  pad <- .055*(high-low);low <- low-pad;high <- high+pad;span <- high-low
  # Match ms_hist_draw_joint_3d_panels: original on-page frame in
  # (skew, CV, kurt) order is (230,85,0; 23,-72,-205). Reorder to
  # (CV,skew,kurt), preserving its angle and aspect ratio exactly.
  panel_w <- 570; panel_h <- 365
  frame <- 1.16*paper_lmr_frame()[,c(2L,1L,3L),drop=FALSE]
  camera <- sweep(frame,1L,c(panel_w,panel_h),"/")
  # Reuse the continuous theory sheets from the observed-ratio figure.
  order_sck <- c(2L,1L,3L)
  planes <- focused_observed$observed_population_sheets(theory,low[order_sck],high[order_sck])
  normalized <- function(m)sweep(sweep(as.matrix(m),2L,low,"-"),2L,span,"/")

  graphics::par(mar=rep(0,4),oma=rep(0,4),family=paper_font(),cex=1,xaxs="i",yaxs="i",xpd=FALSE,lend="round",ljoin="round")
  graphics::plot.new()
  graphics::plot.window(c(0,page_width),c(page_height,0))
  ink<-unname(colours["ink"])
  dimcol<-unname(colours["dim"])
  tx<-function(x,y,t,sz=10,b=FALSE,col=ink,adj=0,rot=0)graphics::text(
    x,y,t,font=if(b)2 else 1,col=col,adj=c(adj,.5),cex=sz/12,srt=rot)
  sg<-function(x,y,X,Y,col="#DCDCDC",lwd=1,lty=1)graphics::segments(x,y,X,Y,col=col,lwd=lwd,lty=lty)
  fade<-function(col,a)grDevices::adjustcolor(unname(col),alpha.f=a)

  draw_panel<-function(g,level,x,y,w,h) {
    stopifnot(w==panel_w,h==panel_h)
    map<-function(m)sweep(sweep(m,2,c(w,h),"*"),2,c(x+(w-sum(frame[1,]))/2,y+.90*h),"+")
    local3<-function(v)map(as.matrix(v)%*%t(camera))
    unitrow<-function(v)matrix(v,nrow=1)
    cv<-c(1,0,0); sk<-c(0,1,0); ku<-c(0,0,1)
    for(j in 1:3) {
      ticks<-pretty(c(low[j],high[j]),n=3)
      for(t in ticks[ticks>low[j] & ticks<high[j]]) {
        f<-(t-low[j])/span[j]
        a<-switch(j,sk+cv*f,sk*f,ku*f)
        q<-local3(unitrow(a))
        lab<-sub("^-0.0$","0.0",formatC(t,format="f",digits=1))
        if(j==1)tx(q[1]+8,q[2]+4,lab,10.0,col=ink)
        if(j==2)tx(q[1],q[2]+11,lab,10.0,col=ink,adj=.5)
        if(j==3)tx(q[1]-7,q[2],lab,10.0,col=ink,adj=1)
      }
    }
    q<-local3(unitrow(sk*.48));tx(q[1],q[2]+27,"L-skewness",10.4,TRUE,adj=.5)
    q<-local3(unitrow(sk+cv*.49));tx(q[1]+24,q[2]+37,"L-CV",10.4,TRUE,adj=.5)
    q<-local3(unitrow(ku*.51));tx(q[1]-42,q[2],"L-kurtosis",10.4,TRUE,adj=.5,rot=90)

    for(sheet in planes)graphics::polygon(local3(normalized(sheet$xyz[,order_sck,drop=FALSE])),
      col=fade(family[sheet$family],theory_surface_style$alpha),border=NA)
    paper_lmr_box(local3)
    # Same vector ellipsoid geometry as the earlier observed panels, with
    # lighter individual archive traces and distinct regional/benchmark styles.
    member <- g$Model%in%ids
    obs <- g$Model=="Observed"; st <- g$Model=="Stationary"; weather <- g$Model=="PNWNAmet"
    roles <- ifelse(member,"model",ifelse(obs,"observed",ifelse(st,"baseline",ifelse(weather,"weather","transfer"))))
    col <- ifelse(obs,"#181818",ifelse(st,"#888888",ifelse(weather,weather_colour,unname(scenario_colours[g$Scenario]))))
    sty <- data.frame(ink=col,ring_ink=col,lty=ifelse(weather,3L,ifelse(st | g$Scenario=="ssp585",2L,1L)),
      rim_alpha=ifelse(member,.18,.96),rim_lwd=ifelse(member,.65,1.9),
      ring_front_alpha=rep(.65,nrow(g)),ring_back_alpha=rep(.35,nrow(g)),ring_lwd=ifelse(member,0,.85),
      marker_col=vapply(seq_len(nrow(g)),function(i)fade(col[i],if(member[i]).25 else 1),character(1L)),
      marker_bg=col,pch=ifelse(st,0L,ifelse(weather,17L,ifelse(g$Scenario=="ssp585",1L,16L))),
      marker_cex=ifelse(member,.40,1.0),marker_lwd=ifelse(member,.6,1.3),stringsAsFactors=FALSE)
    orb_draw(as.matrix(g[series]),lapply(seq_len(nrow(g)),function(i)covariance(g[i,,drop=FALSE])),
      level/100,roles,g$Model,g$Scenario,low,span,camera,map,w,h,style=sty)
  }


  left <- 46; right <- page_width-left
  tx(page_width/2,30,sprintf("Historical low-flow distribution agreement, %d–%d",
     min(result$years),max(result$years)),16,TRUE,adj=.5)
  sg(left,48,right,48,"#C7C7C7",.8)
  tx(70,70,"(a) Raw VIC low-flows",15,TRUE)
  tx(740,70,"(b) Regularized precipitation transfer",15,TRUE)
  draw_panel(groups[[1L]],95L,95,91,panel_w,panel_h)
  draw_panel(groups[[2L]],95L,765,91,panel_w,panel_h)
  sg(page_width/2,60,page_width/2,466,"#E0E0E0",.7)

  legend_x <- c(58,275,465,685,905,1125)
  legend_labels <- c("Observed Goat","Stationary","SSP2-4.5 RFA","SSP5-8.5 RFA","PNWNAmet","Individual GCMs")
  legend_cols <- c("#181818","#888888",unname(scenario_colours),weather_colour,"#9E9E9E")
  legend_lty <- c(1L,2L,1L,2L,3L,1L)
  for(i in seq_along(legend_x)) {
    x <- legend_x[i];sg(x,495,x+30,495,legend_cols[i],if(i==6).7 else 2,legend_lty[i])
    tx(x+37,495,legend_labels[i],11.5)
  }
  tx(66,524,"Family surfaces",11.5,TRUE)
  for(i in seq_along(family)) {
    x <- 248+(i-1L)*145
    graphics::polygon(x+c(-5,10,16,1),524+c(4,4,-4,-4),col=fade(family[i],.5),border=NA)
    tx(x+23,524,names(family)[i],11.4)
  }
  sg(left,548,right,548,"#C7C7C7",.8)
  tx(left,570,"Regional agreement and heterogeneity",15,TRUE)
  # Compact bar key; the manuscript caption carries the methodological details.
  graphics::rect(right-300,563,right-283,577,col="#A8A8A8",border=NA)
  tx(right-275,570,"Raw VIC",11.5)
  key_x <- right-160+0:2*9
  graphics::rect(key_x,563,key_x+9,577,col=c(scenario_colours,weather_colour),border=NA)
  tx(right-124,570,"Transfer",11.5)
  score_names <- c("J50","J95","D")
  get <- function(s,m)pooled[pooled$Scenario==s & pooled$Method==m,score_names,drop=FALSE]
  scores <- rbind(get("ssp245","Raw VIC RFA"),get("ssp245","Tau-scaled RFA"),
    get("ssp585","Raw VIC RFA"),get("ssp585","Tau-scaled RFA"),
    result$weather_raw[score_names],result$weather_scaled[score_names])
  stopifnot(nrow(scores)==6L,all(is.finite(as.matrix(scores))))
  h <- result$h1
  hget <- function(s,m)h$H1[h$Scenario==s & h$Method==m]
  h_values <- c(hget("ssp245","Raw VIC RFA"),hget("ssp245","Tau-scaled RFA"),
    hget("ssp585","Raw VIC RFA"),hget("ssp585","Tau-scaled RFA"))
  stopifnot(length(h_values)==4L,all(is.finite(h_values)))
  group_labels <- c("SSP2-4.5","SSP5-8.5","PNWNAmet")
  barcol <- c("#A8A8A8",scenario_colours[1],"#A8A8A8",scenario_colours[2],"#A8A8A8",weather_colour)
  # A 2 x 2 arrangement keeps the additional H1 panel readable. Unlike
  # agreement metrics, H1 can be negative and has no observed/stationary line.
  heads <- c("(c)  J50 overlap (%)","(d)  J95 overlap (%)","(e)  Mahalanobis distance D","(f)  Hosking–Wallis H1")
  values <- list(scores$J50,scores$J95,scores$D,h_values)
  st <- as.numeric(unlist(result$stationary[1,score_names],use.names=FALSE))
  overlap_limit <- max(20,min(100,ceiling(max(c(st[1:2],unlist(values[1:2])))/20)*20+10))
  draw_bars <- function(k,x0,x1,y0,y1) {
    mid <- (x0+x1)/2
    tx(mid,y0+15,heads[k],14,TRUE,adj=.5)
    ax <- x0+67; end <- x1-25; top <- y0+45; bottom <- y1-48
    v <- values[[k]]
    lim <- if(k<=2L)c(0,overlap_limit) else if(k==3L)c(0,max(pretty(c(0,1.15*max(c(v,st[k]))),n=4))) else {
      r <- range(c(0,1,2,v)); pad <- .15*max(1,diff(r));
      c(if(r[1]<0)r[1]-pad else 0,r[2]+pad)
    }
    y <- function(z)bottom-(bottom-top)*(z-lim[1])/diff(lim)
    ticks <- pretty(lim,n=4);ticks <- ticks[ticks>=lim[1]&ticks<=lim[2]]
    if(k==4L)ticks <- sort(unique(c(ticks,0,1,2)))
    for(t in ticks) {
      sg(ax,y(t),end,y(t),"#E3E3E3",.62)
      tx(ax-8,y(t),format(t,trim=TRUE),11,col=ink,adj=1)
    }
    sg(ax,top,ax,bottom,"#777777",.8)
    sg(ax,y(0),end,y(0),"#777777",.8)
    n <- length(v);ng <- n/2L
    centres <- ax+(end-ax)*(rep((seq_len(ng)-.5)/ng,each=2)+rep(c(-.10,.10)/ng,ng))
    half <- (end-ax)*.085/ng
    if(k<=3L)sg(ax,y(st[k]),end,y(st[k]),"#777777",1.15,2L)
    else {
      sg(ax,y(1),end,y(1),"#777777",1.1,2L)
      sg(ax,y(2),end,y(2),"#555555",1.1,3L)
    }
    for(j in seq_len(n)) {
      yy <- y(v[j]);zero <- y(0)
      if(v[j]!=0)graphics::rect(centres[j]-half,min(yy,zero),centres[j]+half,max(yy,zero),col=barcol[j],border=NA)
      else sg(centres[j]-half,zero,centres[j]+half,zero,barcol[j],2)
      tx(centres[j],yy+(if(v[j]<0)10 else -10),formatC(v[j],digits=if(k<=2L)1 else 2,format="f"),11.5,TRUE,adj=.5)
    }
    for(j in seq_len(ng))tx(mean(centres[(2*j-1):(2*j)]),bottom+20,group_labels[j],11.5,TRUE,adj=.5)
    if(k<=3L)tx(mid,bottom+38,paste0("Dashed: stationary (",formatC(st[k],digits=if(k<=2L)1 else 2,format="f"),")"),10.7,col=dimcol,adj=.5)
    else tx(mid,bottom+38,"H1 < 1: acceptable; 1–<2: possible; >= 2: definite heterogeneity",10.5,col=dimcol,adj=.5)
  }
  draw_bars(1L,left,700,590,830)
  draw_bars(2L,700,right,590,830)
  draw_bars(3L,left,700,835,1075)
  draw_bars(4L,700,right,835,1075)
  sg(700,596,700,1075,"#E3E3E3",.6)
  invisible(out_pdf)
}

# Measured history and the individual forcing archives for the three rolling figures.
focus_archive_palette <- c("CNRM-ESM2-1"="#32678A", "FGOALS-g3"="#B47B39",
  "IPSL-CM6A-LR"="#79618F", "MIROC-ES2L"="#557C45", "MPI-ESM1-2-HR"="#9B484B",
  "MRI-ESM2-0"="#6595AC", "NorESM2-LM"="#A49842", "TaiESM1"="#9B7396",
  "UKESM1-0-LL"="#805C43")
focus_trace_palette <- focus_archive_palette[goat_main_models()]

focus_trace_moments <- function(x) {
  n <- length(x)
  if (n != goat_window_size() || any(!is.finite(x))) stop(goat_window_label("A plotted window requires 40 complete seasons."))
  i <- seq_len(n) - 1L
  v <- sort(x)
  # Unbiased probability-weighted moments and the first four sample L-moments.
  b <- vapply(0:3, function(k) sum(v * choose(i, k)) / (n * choose(n-1L, k)), numeric(1))
  l <- c(b[1L], 2*b[2L]-b[1L], 6*b[3L]-6*b[2L]+b[1L],
         20*b[4L]-30*b[3L]+12*b[2L]-b[1L])
  if (l[1L] <= 0 || l[2L] <= 0) stop("Undefined sample L-moment ratio.")
  setNames(c(l, l[2]/l[1], l[3]/l[2], l[4]/l[2]),
           c("L1","L2","L3","L4","LCV","Lskewness","Lkurtosis"))
}

focus_rolling_traces <- function(year, value, series, model, scenario, segment,
                                 summarize=focus_trace_moments) {
  stopifnot(length(year)==length(value), !anyDuplicated(year))
  keep <- which(is.finite(value))
  keep <- keep[order(year[keep])]
  yrs <- year[keep]; vals <- value[keep]
  if (length(yrs)<goat_window_size()) stop("Insufficient complete seasons for ", series, ".")
  endpoints <- seq.int(goat_window_size(),length(yrs))
  rows <- lapply(endpoints, function(i) {
    ix <- seq.int(i-(goat_window_size()-1L),i)
    ans <- summarize(vals[ix])
    cbind(data.frame(Series=series, Model=model, Scenario=scenario, Segment=segment,
      StartYear=yrs[ix[1L]], EndYear=yrs[i], N=length(ix), Years=paste(yrs[ix],collapse=" ")),
      as.data.frame(as.list(ans),check.names=FALSE))
  })
  do.call(rbind,rows)
}

focus_trace_inputs <- function(data_dir) {
  rd <- function(f) utils::read.csv(file.path(data_dir,f),stringsAsFactors=FALSE,check.names=FALSE)
  w <- rd("Future/QDM_L1_windows.csv")
  source_annual <- rd("Future/Future_annual_source_values.csv")
  expected <- table(source_annual$Series)-goat_window_size()+1L
  actual <- table(w$Series)
  stopifnot(!anyDuplicated(w[c("Series","EndYear")]), all(w$N==goat_window_size()),
    all(w$EndYear-w$StartYear==goat_window_size()-1L),setequal(w$Model,names(focus_trace_palette)),
    all(expected>0L),setequal(names(expected),names(actual)),
    all(as.integer(actual[names(expected)])==as.integer(expected)),nrow(w)==sum(expected),
    all(c("ssp245","ssp585") %in% w$Scenario))
  w$Segment <- "Continuous model years"
  w$Years <- vapply(w$StartYear,function(y) paste(seq.int(y,y+(goat_window_size()-1L)),collapse=" "),character(1))
  keep <- c("Series","Model","Scenario","Segment","StartYear","EndYear","N","Years","L1")
  w <- w[keep]
  flow <- rd("Observed/Annual_observed_and_weather_driven_minima.csv")
  obs <- focus_rolling_traces(flow$Year,flow$Goat,"Measured Goat","WSC 08NH004",
                               "observed","Complete measured seasons")
  paired <- flow[is.finite(flow$VIC)&is.finite(flow$Goat),]
  paired <- paired[order(paired$Year),]
  train <- paired[seq_len(nrow(paired)%/%2L),]
  stopifnot(nrow(train)>=5L,all(train$VIC>0),all(train$Goat>0))
  correct_mean <- function(x) {
    p <- (rank(x,ties.method="average")-.5)/length(x)
    q <- function(y) as.numeric(stats::quantile(y,p,type=5L,names=FALSE))
    c(L1=mean(x*q(train$Goat)/q(train$VIC)))
  }
  weather <- focus_rolling_traces(flow$Year,flow$VIC,"PNWNAmet VIC","PNWNAmet",
                                   "weather","Continuous PNWNAmet years",correct_mean)

  s <- rd("SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz")
  station <- s[s$Predictor=="P_08_09" & s$Series=="Creston" & is.finite(s$Value) &
                s$CommonComplete,c("Year","Value")]
  all_obs <- station[order(station$Year),]
  first_model_year <- min(w$StartYear)
  station <- all_obs[all_obs$Year>=first_model_year,]
  stopifnot(!anyDuplicated(station$Year),nrow(station)>=goat_window_size())
  pc <- focus_rolling_traces(all_obs$Year,all_obs$Value,"Measured Creston","ECCC 1142160",
                            "observed","Complete measured seasons")
  end <- max(station$Year)
  model <- rd("Future/Future_annual_source_values.csv")
  ids <- unique(model$Series)
  goat_assert_members(model)
  stopifnot(length(ids)==2L*length(goat_main_models()),setequal(ids,w$Series),!anyDuplicated(model[c("Series","Year")]))
  parts <- lapply(ids,function(id) {
    z <- model[model$Series==id,]
    z <- z[order(z$Year),]
    stopifnot(all(diff(z$Year)==1L),all(is.finite(z$AugSep_mm)))
    common <- z[match(station$Year,z$Year),]
    stopifnot(identical(common$Year,station$Year))
    fit <- focus_rolling_traces(common$Year,common$AugSep_mm,id,z$Model[1],z$Scenario[1],
                               "Exact Creston years")
    future <- focus_rolling_traces(z$Year,z$AugSep_mm,id,z$Model[1],z$Scenario[1],
                                  "Continuous model years")
    # The two definitions can have different 40-season sets immediately after
    # the station record ends. Plot them as two separate segments in every panel.
    rbind(fit,future[future$EndYear>end,])
  })
  pweather <- NULL
  pnw_file <- file.path(data_dir,"Ellipsoids","PNWNAmet_AugSep.csv")
  if(file.exists(pnw_file)) {
    pnw <- utils::read.csv(pnw_file)
    stopifnot(all(c("Year","Value")%in%names(pnw)),!anyDuplicated(pnw$Year))
    available <- all_obs$Year[is.finite(all_obs$Value)]
    # Retain the actual station season set over the comparison period, including
    # every available pre-GCM weather year covered by the station.
    use <- c(available[available<min(station$Year)],station$Year)
    pnw <- pnw[pnw$Year %in% use,]
    pweather <- focus_rolling_traces(pnw$Year,pnw$Value,"PNWNAmet precipitation",
      "PNWNAmet","weather","Exact Creston years")
  }
  flow_out <- rbind(obs[keep],weather[keep],w)
  px <- do.call(rbind,c(list(pc,pweather),parts))
  stopifnot(!anyDuplicated(px[c("Series","EndYear")]),all(px$N==goat_window_size()))
  list(flow=flow_out,precipitation=lm_ratio_audit(px))
}

focus_trace_labels <- function(vals, yrange) {
  direction <- order(vals)
  spread <- diff(yrange)
  y <- vals[direction]
  sep <- spread*.056
  floor_y <- yrange[1L]+.031*spread; ceiling_y <- yrange[2L]-.035*spread
  # Isotonic fit is the least-squares spacing of the endpoint labels.
  step <- (seq_along(y)-1L)*sep
  centres <- stats::isoreg(seq_along(y),y-step)$yf
  y <- pmax(floor_y,pmin(ceiling_y-max(step),centres))+step
  y[order(direction)]
}

focus_precip_trace_page <- function(d,path) {
  topics <- c("LCV","Lskewness","Lkurtosis")
  ink <- "#292929";obscol <- "#1B1B1B";wc <- "#6A6A6A";muted <- "#565656"
  labs <- c(LCV="L-CV",Lskewness="L-skewness",Lkurtosis="L-kurtosis")
  title <- "August–September precipitation at Creston"
  height <- 9.95
  paper_pdf(path,width=13.7,height=height,onefile=TRUE)
  on.exit(grDevices::dev.off())
  # The two SSP columns share a heading, a key and the same limits for each row.
  # Numbered terminal labels sit beyond the final window.
  panels <- seq_len(2L*length(topics))+1L
  key_panel <- tail(panels,1L)+1L
  graphics::layout(matrix(c(1L,1L,panels,key_panel,key_panel),ncol=2,byrow=TRUE),
                   heights=c(.58,rep(2.12,length(topics)-1L),2.12,1.20))
  graphics::par(oma=c(.34,.38,.20,.34),family=paper_font(),las=1,cex=1)
  frame <- function() {
    graphics::par(mar=c(0,0,0,0))
    graphics::plot.new(); graphics::plot.window(xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i")
  }
  put <- function(x,y,label,...)graphics::text(x,y,label,adj=c(0,.5),...)
  frame()
  put(.019,.55,title,col=ink,cex=1.10)
  ssps <- c("ssp245","ssp585")
  for(i in seq_along(topics)){
    key <- topics[i]
    finite <- d[is.finite(d[[key]]),]
    vals <- finite[[key]]
    yr <- range(vals);yr <- yr+c(-.11,.13)*diff(yr)
    ab <- range(d$EndYear)
    x0 <- floor(ab[1L]/5)*5
    for(s in seq_along(ssps)){
      bottom <- i==length(topics)
      graphics::par(mar=c(if(bottom)2.7 else 1.12,3.93,if(i==1)2.05 else 1.48,1.40),
                    mgp=c(1.85,.40,0),tcl=-.19,col.axis=muted,cex.axis=.73)
      graphics::plot(NA,xlim=c(x0,ab[2L]+8),ylim=yr,xaxs="i",yaxs="i",
                     axes=FALSE,xlab="",ylab="")
      yat <- pretty(yr,n=4);yat <- yat[yat>=yr[1L]&yat<=yr[2L]]
      graphics::axis(2,at=yat,col="black",col.ticks="black",line=.1)
      ticks <- c(if(x0<=1952)1951 else 1961,1980,2000,2020,2040,2060,2080,2100)
      if(bottom) {
        graphics::axis(1,at=ticks,labels=ticks,col="#9C9C9C",col.ticks="#9C9C9C",cex.axis=.78)
        invisible(NULL)
      }
      block <- d[d$Scenario==ssps[s],]
      modelnames <- names(focus_trace_palette);labels <- seq_along(modelnames)
      endvals <- rep(NA_real_,length(labels))
      for(j in seq_along(modelnames)){
        z <- block[block$Model==modelnames[j],]
        z <- z[order(z$EndYear),]
        for(seg in unique(z$Segment)){
          p <- z[z$Segment==seg,]
          graphics::lines(p$EndYear,p[[key]],col=focus_trace_palette[j],lwd=.85,lty=paper_model_lty[j])
        }
        if(nrow(z) && tail(z$EndYear,1L)==ab[2L]) endvals[j] <- tail(z[[key]],1L)
      }
      end_ok <- which(is.finite(endvals))
      if(length(end_ok)) {
        ylab <- focus_trace_labels(endvals[end_ok],yr)
        graphics::points(rep(ab[2L],length(end_ok)),endvals[end_ok],pch=16,cex=.36,col=focus_trace_palette[end_ok])
        graphics::segments(ab[2L]+.62,endvals[end_ok],ab[2L]+2.95,ylab,col="#ADADAD",lwd=.55,lty="22")
        graphics::text(ab[2L]+3.55,ylab,labels[end_ok],adj=c(0,.5),cex=.68,font=2,col=focus_trace_palette[end_ok])
      }
      weather <- d[d$Scenario=="weather",]
      if(nrow(weather)){
        graphics::lines(weather$EndYear,weather[[key]],col="white",lwd=3.05)
        graphics::lines(weather$EndYear,weather[[key]],col=wc,lwd=1.95,lty="42")
        graphics::points(tail(weather$EndYear,1L),tail(weather[[key]],1L),pch=17,cex=.72,col=wc)
      }
      observed <- finite[finite$Scenario=="observed",]
      graphics::lines(observed$EndYear,observed[[key]],col=obscol,lwd=2.9)
      graphics::points(tail(observed$EndYear,1L),tail(observed[[key]],1L),pch=16,cex=.72,col=obscol)
      if(i==1L) graphics::mtext(c("SSP2-4.5","SSP5-8.5")[s],side=3,line=1.15,
                                 adj=0,cex=1.1,col=ink,font=2)
      panel_letter <- letters[(i-1L)*2L+s]
      graphics::mtext(paste0("(",panel_letter,")    ",labs[key]),side=3,line=.13,adj=0,
                      font=2,col=ink,cex=.89)
    }
  }
  frame()
  graphics::segments(.020,.94,.98,.94,col="#DEDEDE",lwd=.8)
  key_line <- function(x,y,col,lty,label,symbol,lwd,fill=NA){
    graphics::segments(x,y,x+.030,y,lwd=lwd,col=col,lty=lty)
    graphics::points(x+.030,y,pch=symbol,cex=.82,col=col,bg=fill)
    put(x+.041,y,label,cex=.79,col=ink,font=2)
  }
  obs <- d[d$Scenario=="observed",];w <- d[d$Scenario=="weather",]
  key_line(.020,.765,obscol,1,sprintf("Measured Creston precipitation  (%d–%d)",min(obs$EndYear),max(obs$EndYear)),16,2.9)
  if(nrow(w))key_line(.47,.765,wc,"42",sprintf("PNWNAmet gridded precipitation  (%d–%d)",min(w$EndYear),max(w$EndYear)),17,1.95)
  # Each terminal number is also printed alongside its model name in the key.
  for(j in seq_along(focus_trace_palette)){
    x <- .022+((j-1L)%%5L)*.193
    y <- if(j<=5L).563 else .375
    col <- focus_trace_palette[j]
    graphics::segments(x,y,x+.019,y,col=col,lwd=1.05,lty=paper_model_lty[j])
    put(x+.024,y,paste0(j,"  ",names(focus_trace_palette)[j]),col=ink,cex=.78)
  }
  invisible(path)
}

# Only active precipitation diagnostics and rolling L1 evidence are generated.
focus_trace_tables <- function(data_dir,precip_pdf,input_root=NULL) {
  x <- focus_trace_inputs(data_dir)
  focus_arrow_extension(data_dir,input_root)
  utils::write.csv(x$flow,file.path(data_dir,"Goat_flow_calibration_window_traces.csv"),row.names=FALSE,na="")
  utils::write.csv(x$precipitation,file.path(data_dir,"Creston_precipitation_calibration_window_traces.csv"),row.names=FALSE,na="")
  focus_precip_trace_page(x$precipitation,precip_pdf)
  invisible(precip_pdf)
}

# The prespecified transfer uses all paired, complete August–September precipitation and September flow seasons.
# The historical environment supplies the exact regional quadrature and L-moment covariance.
focused_observed <- new.env(parent=historical)
focused_observed$theory_surface_style <- theory_surface_style
focused_observed$orb_draw <- orb_draw
focused_observed$orb_style <- orb_style
focused_observed$paper_font <- paper_font
focused_observed$paper_lmr_frame <- paper_lmr_frame
focused_observed$paper_lmr_box <- paper_lmr_box
evalq({
observed_paired_seasons <- function(run_dir) {
  root <- file.path(run_dir,"Fresh_Observations")
  station <- utils::read.csv(file.path(root,"Creston","daily","1142160.csv.gz"),
                             colClasses=c(Date="character"),stringsAsFactors=FALSE)
  flow <- utils::read.csv(file.path(root,"daily_08NH004.csv"),
                          colClasses=c(Date="character"),stringsAsFactors=FALSE)
  stopifnot(all(station$ClimateID=="1142160"),!anyDuplicated(station$Date),!anyDuplicated(flow$Date))
  flow <- flow[flow$Status %in% "Approved" & substr(flow$Date,6L,7L)=="09",c("Date","Flow")]
  station <- station[substr(station$Date,6L,7L) %in% c("08","09"),c("Date","Precip_mm")]
  years <- sort(as.integer(intersect(substr(flow$Date,1L,4L),substr(station$Date,1L,4L))))
  precip <- setNames(station$Precip_mm,station$Date)
  discharge <- setNames(flow$Flow,flow$Date)
  sept <- sprintf("09-%02d",seq_len(30L))
  aug_sept <- c(sprintf("08-%02d",seq_len(31L)),sept)
  out <- lapply(years,function(year) {
    q <- unname(discharge[paste(year,sept,sep="-")])
    p <- unname(precip[paste(year,aug_sept,sep="-")])
    if(any(!is.finite(q)) || any(!is.finite(p)))return(NULL)
    stopifnot(all(q>=0),all(p>=0))
    low <- min(vapply(seq_len(26L),function(i)mean(q[i:(i+4L)]),numeric(1)))
    data.frame(Year=year,Goat=low,P_08_09=sum(p))
  })
  annual <- do.call(rbind,out)
  stopifnot(nrow(annual)>=10L,!anyDuplicated(annual$Year),!is.unsorted(annual$Year))
  annual
}

ms_hist_joint_covariance_check <- function(S, n, label) {
  S <- as.matrix(S)
  if (!identical(dim(S), c(as.integer(n), as.integer(n))) || any(!is.finite(S)))
    stop(label, ": expected a finite ", n, " x ", n, " covariance matrix")
  scale <- max(abs(S), .Machine$double.eps)
  if (max(abs(S - t(S))) > 1e-9 * scale)
    stop(label, ": covariance is not symmetric")
  S <- (S + t(S))/2
  ev <- eigen(S, symmetric=TRUE, only.values=TRUE)$values
  if (min(ev) <= 1e-12 * max(ev))
    stop(label, ": covariance is singular or not positive definite; no ellipse was fabricated")
  S
}

observed_family_colours <- theory_surface_style$colours

observed_population_sheets <- function(theory, lower, upper) {
  stopifnot(all(c("Family","ShapeIndex","Lskew","Lkurt","LCV") %in% names(theory)),
            setequal(names(observed_family_colours),theory$Family))
  pieces <- list()
  for(f in names(observed_family_colours)) {
    grid <- theory[theory$Family==f,]
    cap <- c(max(min(grid$LCV),lower[2]),min(max(grid$LCV),upper[2]))
    stopifnot(cap[1]<cap[2])
    v <- unique(grid[c("ShapeIndex","Lskew","Lkurt")])
    v <- v[order(v$Lskew),]
    stopifnot(!anyDuplicated(v$ShapeIndex),!anyDuplicated(v$Lskew),all(is.finite(as.matrix(v))))
    xlim <- c(max(lower[1],min(v$Lskew)), min(upper[1],max(v$Lskew)))
    stopifnot(diff(xlim)>0)
    x <- sort(unique(c(xlim,v$Lskew[v$Lskew>xlim[1] & v$Lskew<xlim[2]])))
    at <- function(xx) stats::approx(v$Lskew,v$Lkurt,xout=xx,ties="ordered")$y
    z <- at(x)
    # Add exact crossings in the kurtosis dimension before clipping. Sweeping
    # each continuous curve along L-CV creates one uninterrupted surface.
    for(limit in c(lower[3],upper[3])) {
      a <- head(z,-1L); b <- tail(z,-1L)
      j <- which((a-limit)*(b-limit)<0)
      if(length(j)) {
        x <- sort(c(x,x[j]+(x[j+1L]-x[j])*(limit-a[j])/(b[j]-a[j])))
        z <- at(x)
      }
    }
    midpoint <- (head(z,-1L)+tail(z,-1L))/2
    use <- which(midpoint>=lower[3] & midpoint<=upper[3])
    if(!length(use))next
    for(j in split(use,cumsum(c(TRUE,diff(use)!=1L)))) {
      j <- c(j,tail(j,1L)+1L)
      front <- cbind(x[j],cap[1],z[j]);back <- cbind(x[j],cap[2],z[j])
      pieces[[length(pieces)+1L]] <- list(family=f,xyz=rbind(front,back[nrow(back):1L,,drop=FALSE]))
    }
  }
  stopifnot(setequal(vapply(pieces,function(x)x$family,""),names(observed_family_colours)))
  pieces
}

ms_hist_draw_joint_3d_panels <- function(centers, covariance, roles, theory, heading = "", embedded=FALSE, panel_ids=NULL) {
  covariance <- lapply(covariance, ms_hist_joint_covariance_check, n=3L, label="Three-ratio ellipsoid")
  half_width <- lapply(covariance, function(s) sqrt(stats::qchisq(.95,3) * diag(s)))
  ranges <- rbind(do.call(rbind, Map(`-`,centers,half_width)),
                  do.call(rbind, Map(`+`,centers,half_width)))
  lower <- apply(ranges, 2L, min)
  upper <- apply(ranges, 2L, max)
  margin <- .045 * (upper-lower)
  lower <- lower-margin
  upper <- upper+margin
  ticks <- Map(function(a,b) {
    v <- pretty(c(a,b), n=4); v[v >= a & v <= b]
  }, lower, upper)
  # Identical axes, scale and camera on both panels. Columns describe the
  # on-page horizontal and vertical displacement along each data axis.
  frame <- paper_lmr_frame()
  camera <- sweep(frame, 2L, upper-lower, "/")
  # The page axes are skewness, CV and kurtosis. Pass the same projection and
  # covariance to the shared renderer in its expected order: CV, skewness, kurtosis.
  canonical <- c(2L,1L,3L)
  region_centres <- do.call(rbind,centers)[,canonical,drop=FALSE]
  region_covariances <- lapply(covariance,function(S) S[canonical,canonical,drop=FALSE])
  panel_size <- c(315,277)
  region_camera <- sweep(frame[,canonical,drop=FALSE],1L,panel_size,"/")
  planes <- observed_population_sheets(theory, lower, upper)
  # Order the translucent reference sheets along the viewing axis. Data
  # ellipsoids are drawn above this layer so their intersections stay legible.
  normal <- c(17425,-47150,18515)
  depth <- vapply(planes,function(sheet)sum(normal*(colMeans(sheet$xyz)-lower)/(upper-lower)),numeric(1))
  planes <- planes[order(depth)]
  ink <- "#313131"; muted <- "#575757"; grid <- "#E2E2E2"
  if (!embedded) graphics::par(mfrow=c(1L,1L),mar=rep(0,4),oma=rep(0,4))
  graphics::par(family=paper_font(),ps=if (embedded) graphics::par("ps") else 12,cex=1,xaxs="i",yaxs="i")
  graphics::plot.new()
  graphics::plot.window(xlim=c(-30,905),ylim=c(if (embedded) 420 else 720,0))
  label <- function(x,y,value,size=12,face=1,color=ink,align=0,angle=0) {
    graphics::text(x,y,value,adj=c(align,.5),srt=angle,cex=size/12,font=face,col=color)
  }
  if (nzchar(heading)) label(33,19,heading,17,2)
  levels <- c(.50,.95)
  if(is.null(panel_ids)) panel_ids <- if(embedded) c("i","ii") else letters[1:2]
  for (panel in seq_along(levels)) {
    level <- levels[panel]
    x0 <- c(94,503)[panel]; y0 <- 336
    panel_id <- panel_ids[panel]
    label(x0-43,if(nzchar(heading)) 48 else 35,sprintf("(%s)    %d%% joint regions",panel_id,round(100*level)),17,2)
    project <- function(x) {
      scaled <- sweep(as.matrix(x),2L,lower,"-")
      sweep(scaled %*% t(camera),2L,c(x0,y0),"+")
    }
    cube <- function(x,y,z) c(x0,y0) + as.numeric(frame %*% c(x,y,z))
    line <- function(a,b,color,width=1) {
      graphics::segments(a[1L],a[2L],b[1L],b[2L],col=color,lwd=width)
    }
    for(sheet in planes) {
      graphics::polygon(project(sheet$xyz),border=NA,
                        col=grDevices::adjustcolor(observed_family_colours[sheet$family],alpha.f=theory_surface_style$alpha))
    }
    num <- function(x) formatC(x, digits=2,format="f")
    for (i in 1:3) {
      for (value in ticks[[i]]) {
        f <- (value-lower[i])/(upper[i]-lower[i])
        if (i==1L) {
          a<-cube(f,0,0); line(a,a+c(0,2),grid,.65)
          label(a[1],a[2]+11,num(value),10.5,color=muted,align=.5)
        } else if (i==2L) {
          a<-cube(1,f,0); line(a,a+c(2,1),grid,.65)
          label(a[1]+8,a[2]+3,num(value),10.5,color=muted)
        } else {
          a<-cube(0,0,f); line(a,a+c(-2,0),grid,.65)
          label(a[1]-8,a[2],num(value),10.5,color=muted,align=1)
        }
      }
    }
    paper_lmr_box(function(v) sweep(as.matrix(v) %*% t(frame[,canonical,drop=FALSE]),
                                      2L,c(x0,y0),"+"))
    label(x0+120,y0+46,"L-skewness",11.5,2,align=.5)
    label(x0+308,y0+36,"L-CV",11.5,2,align=.5)
    label(x0-48,y0-96,"L-kurtosis",12,2,align=.5,angle=90)
    map <- function(xy) sweep(sweep(xy,2L,panel_size,"*"),2L,c(x0,y0),"+")
    orb_draw(region_centres,region_covariances,level,roles,
             rep("",length(roles)),rep("",length(roles)),
             lower[canonical],(upper-lower)[canonical],region_camera,map,panel_size[1],panel_size[2])
  }
  invisible(label)
}

cc_joint_plot <- function(held_reference,theory,panel_ids=NULL) {
  ids <- c("GOAT_OBS","P_08_09","GOAT_STATIONARY")
  stopifnot(!anyDuplicated(held_reference$PredictorID), all(ids %in% held_reference$PredictorID))
  cols <- c("Pred2","Pred3","Pred4","Cov22","Cov23","Cov24","Cov33","Cov34","Cov44",
            "Jaccard50","Jaccard95","Distance")
  rows <- held_reference[match(ids,held_reference$PredictorID),cols,drop=FALSE]
  z <- lapply(seq_len(nrow(rows)),function(i) as.numeric(rows[i,c("Pred3","Pred2","Pred4")]))
  cov <- lapply(seq_len(nrow(rows)),function(i) {
    v <- as.numeric(rows[i,c("Cov22","Cov23","Cov24","Cov33","Cov34","Cov44")])
    S <- matrix(v[c(1,2,3,2,4,5,3,5,6)],3L)
    S[c(2,1,3),c(2,1,3)]
  })
  names(z) <- names(cov) <- ids
  D <- vapply(z,function(p) sqrt(stats::mahalanobis(p,z[[1]],cov[[1]])),0.0)
  stopifnot(all(abs(D-rows$Distance)<1e-8))
  roles <- c("observed","transfer","baseline")
  ms_hist_draw_joint_3d_panels(z,cov,roles,theory,
     heading="",embedded=TRUE,panel_ids=panel_ids)
  invisible(NULL)
}
}, envir=focused_observed)

focus_observed_transfer <- function(data_dir,input_root) {
  theory <- utils::read.csv(file.path(data_dir,"Ellipsoids","Population_3D_family_surfaces.csv"),
    stringsAsFactors=FALSE)
  annual <- focused_observed$observed_paired_seasons(input_root)
  settings <- if(exists("settings",goat_tau_state,inherits=FALSE))goat_tau_state$settings else
    list(B=GOAT_RESAMPLES,candidates=GOAT_RESAMPLES,lambda=1,seed=20261211L)
  if(exists("fits",goat_tau_state,inherits=FALSE) &&
     !is.null(goat_tau_state$fits[["5"]])) {
    fit <- goat_tau_state$fits[["5"]]
    stopifnot(isTRUE(all.equal(fit$annual[c("Year","Goat","P_08_09")],
      annual[c("Year","Goat","P_08_09")],check.attributes=FALSE)))
  } else {
    fit <- goat_tau_cached_evaluation(annual,B=settings$B,candidates=settings$candidates,
      lambda=if(is.null(settings$lambda))1 else settings$lambda,seed=settings$seed)
  }
  held <- goat_tau_scores(fit)
  splits <- data.frame(Year=annual$Year,
    Block=ifelse(annual$Year%in%fit$train_years,"Training","Selection"))
  out <- file.path(data_dir,"Observed")
  selected <- goat_tau_write_evaluation(fit,out)
  utils::write.csv(held,file.path(out,"Paired_50_50_reference_scores.csv"),row.names=FALSE,na="")
  co <- data.frame(Design="Paired chronological 50/50 selection",PredictorID="P_08_09",
    Predictor="Aug–Sep total precipitation",Variable="P",StartMonth=8L,EndMonth=9L,
    NTrain=fit$ntrain,StartYear=min(fit$train_years),EndYear=max(fit$train_years),
    PredictorTau2=fit$point$p_train[1L],PredictorTau3=fit$point$p_train[2L],PredictorTau4=fit$point$p_train[3L],
    GoatTau2=fit$point$q_train[1L],GoatTau3=fit$point$q_train[2L],GoatTau4=fit$point$q_train[3L],
    Rho2=fit$beta[1L],Rho3=fit$beta[2L],Rho4=fit$beta[3L],Estimable=TRUE,
    Lambda=fit$settings$lambda,SelectedBootstrap=fit$point$selected_index,
    SelectionDistance=fit$point$distance,IndependentValidation=FALSE)
  utils::write.csv(co,file.path(out,"Paired_50_50_precipitation_transfer_coefficients.csv"),row.names=FALSE,na="")
  utils::write.csv(cbind(annual,Block=splits$Block),
    file.path(out,"Paired_50_50_annual_inputs_and_splits.csv"),row.names=FALSE,na="")
  list(held=held,splits=splits,theory=theory,fit=fit,coefficients=selected)
}


# L1 benchmark, measured at Goat through the gauge closure and extended from
# frozen Arrow-to-Goat QDM calibration, with target ranks recomputed in each window.
focus_arrow_extension <- function(data_dir,input_root) {
  target <- file.path(data_dir,"Observed")
  history <- utils::read.csv(file.path(target,"Annual_observed_and_weather_driven_minima.csv"))
  last_goat <- 1994L
  station <- function(id) {
    path <- file.path(input_root,"Fresh_Observations",paste0("daily_",id,".csv"))
    daily <- utils::read.csv(path,stringsAsFactors=FALSE)
    stopifnot(all(c("Date","Flow","Source","Status") %in% names(daily)),!anyDuplicated(daily$Date))
    all_sept <- daily[substr(daily$Date,6,7)=="09",]
    approved <- all_sept$Status %in% "Approved" & all_sept$Source %in% "Historical" & is.finite(all_sept$Flow)
    years <- as.integer(substr(all_sept$Date,1,4))
    list(minima=historical$weather_l1_sept_min(all_sept[approved,]),
         n_approved=table(years[approved]),
         n_provisional=table(years[all_sept$Status %in% "Provisional" & is.finite(all_sept$Flow)]),
         range=range(years))
  }
  goat <- station("08NH004")
  arrow <- station("08NH084")
  years <- seq.int(min(goat$range,arrow$range),max(goat$range,arrow$range))
  get_year <- function(x)as.numeric(x[as.character(years)])
  count_year <- function(x){n<-get_year(x);n[is.na(n)]<-0L;as.integer(n)}
  a <- data.frame(Year=years,Goat=get_year(goat$minima),Arrow=get_year(arrow$minima),
                  GoatApprovedDays=count_year(goat$n_approved),ArrowApprovedDays=count_year(arrow$n_approved),
                  ArrowProvisionalDays=count_year(arrow$n_provisional))
  stopifnot(max(a$Year[is.finite(a$Goat)])==last_goat,
            all(a$GoatApprovedDays[is.finite(a$Goat)]==30L),
            all(a$ArrowApprovedDays[is.finite(a$Arrow)]==30L))
  # Both independently read gauge series must match the daily-data preparation
  # over the established weather-driven period, including every incomplete year.
  for (site in c("Goat","Arrow")) {
    matched <- a[[site]][match(history$Year,a$Year)]
    stopifnot(isTRUE(all.equal(matched,history[[site]],tolerance=1e-10)))
  }
  focus_arrow_qdm_build_tables(a,history,target,last_goat)
}

# Ratios of uncorrected August–September precipitation totals at the grid cell.
# GaugeMatched compares precipitation and flow on identical observed seasons.
# StationMatched follows the station record. Continuous uses model calendar years.
# GaugeHistory retains the original Goat–Creston paired seasons before and
# during the climate archive. Only the measured Goat points use this set.
focus_gcm_point_data <- function(data_dir) {
  read <- function(path) utils::read.csv(file.path(data_dir,path), stringsAsFactors=FALSE)
  climate <- read("Future/Future_annual_source_values.csv")
  runs <- read("Future/Matched_model_runs.csv")
  gauge <- read("Observed/Annual_observed_and_weather_driven_minima.csv")
  history <- read("Observed/Observed_calibration_window_rolling_ratios.csv")
  site <- read("SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz")
  met <- read("Ellipsoids/PNWNAmet_AugSep.csv")
  site <- site[site$Series=="Creston" & site$Predictor=="P_08_09" & site$CommonComplete,]
  site <- site[is.finite(site$Value),]
  gauge <- gauge[is.finite(gauge$Goat),]
  stopifnot(!anyDuplicated(site$Year), !anyDuplicated(gauge$Year), !anyDuplicated(met$Year),
    all(is.finite(met$Value)), !anyDuplicated(climate[c("Series","Year")]),
    !anyDuplicated(runs$Series), !anyDuplicated(runs[c("Model","Scenario")]),
    setequal(runs$Scenario,c("ssp245","ssp585")), setequal(unique(runs$Model),goat_main_models()),
    all(table(runs$Model)==2L), setequal(climate$Series,runs$Series),
    all(runs$ClimateRealization==runs$FlowRealization),
    length(unique(runs$HistoricalThroughYear))==1L,
    all(runs$ScenarioFromYear==runs$HistoricalThroughYear+1L))
  last_historical <- unique(runs$HistoricalThroughYear)
  archives <- split(climate, climate$Series)
  model_years <- sort(archives[[1L]]$Year)
  stopifnot(all(diff(model_years)==1L),
    all(vapply(archives,function(z) identical(sort(z$Year),model_years),logical(1))))
  station_years <- sort(intersect(model_years,site$Year))
  gauge_years <- sort(intersect(station_years,gauge$Year))
  windows <- function(y) {
    if(length(y)<goat_window_size()) stop(goat_window_label("Fewer than 40 complete seasons for a ratio comparison."))
    lapply(seq.int(goat_window_size(),length(y)),function(i)y[(i-(goat_window_size()-1L)):i])
  }
  sets <- list(GaugeMatched=windows(gauge_years),StationMatched=windows(station_years),
               Continuous=windows(model_years))
  archive_sets <- names(sets)
  sets$GaugeHistory <- lapply(strsplit(history$Years," ",fixed=TRUE),as.integer)
  stopifnot(all(history$WindowN==goat_window_size()),!anyDuplicated(history$EndYear),
    all(vapply(sets$GaugeHistory,function(y)length(y)==goat_window_size() && !is.unsorted(y,strictly=TRUE) &&
      all(y %in% gauge$Year),logical(1))))
  make <- function(source, model, series, scenario, realization, calendar, year, value, set) {
    selected <- sets[[set]]
    # PNWNAmet ends in 2012. Only include its points when every one of the
    # already selected years is present at the weather cell.
    if(source=="PNWNAmet") {
      selected <- Filter(function(y)all(y %in% year), selected)
      if(!length(selected)) return(NULL)
    }
    first <- vapply(selected,function(y)y[1L],integer(1))
    last <- vapply(selected,function(y)y[goat_window_size()],integer(1))
    metrics <- t(vapply(selected,function(y) {
      x <- value[match(y,year)]
      focus_trace_moments(x)[c("L1","LCV","Lskewness","Lkurtosis")]
    }, c(L1=0,LCV=0,Lskewness=0,Lkurtosis=0)))
    phase <- if(source=="GCM") {
      ifelse(last<=last_historical,"Historical",ifelse(first>last_historical,"Scenario","Mixed"))
    } else if(source=="PNWNAmet") "Weather" else "Observed"
    data.frame(WindowSet=set,Source=source,Series=series,Model=model,Scenario=scenario,
      Realization=realization,Calendar=calendar,StartYear=first,EndYear=last,N=goat_window_size(),
      Years=vapply(selected,paste,collapse=" ",FUN.VALUE=character(1)),Phase=phase,
      L1Unit=if(source=="Goat")"m3/s" else "mm",metrics,check.names=FALSE)
  }
  station <- function(set) make("Creston","ECCC 1142160","Measured Creston","observed",NA_character_,
    "gregorian",site$Year,site$Value,set)
  weather <- function(set) make("PNWNAmet","PNWNAmet","PNWNAmet","weather",NA_character_,
    "standard",met$Year,met$Value,set)
  gauge_point <- make("Goat","WSC 08NH004","Measured Goat","observed",NA_character_,
                      "gregorian",gauge$Year,gauge$Goat,"GaugeMatched")
  records <- list(gauge_point,station("GaugeMatched"),weather("GaugeMatched"),
                  station("StationMatched"),weather("StationMatched"))
  for(i in seq_len(nrow(runs))) {
    r <- runs[i,];z <- archives[[r$Series]]
    stopifnot(all(z$Model==r$Model), all(z$Scenario==r$Scenario),
      all(z$Realization==r$ClimateRealization), all(is.finite(z$AugSep_mm)), all(z$AugSep_mm>=0))
    for(set in archive_sets) {
      records[[length(records)+1L]] <- make("GCM",r$Model,r$Series,r$Scenario,r$ClimateRealization,
                                             r$ClimateCalendar,z$Year,z$AugSep_mm,set)
    }
  }
  historic_goat <- make("Goat","WSC 08NH004","Measured Goat","observed",NA_character_,
                        "gregorian",gauge$Year,gauge$Goat,"GaugeHistory")
  ratio_names <- c("LCV","Lskewness","Lkurtosis")
  stopifnot(identical(historic_goat$Years,history$Years),
    identical(historic_goat$StartYear,history$StartYear),identical(historic_goat$EndYear,history$EndYear),
    max(abs(as.matrix(historic_goat[ratio_names])-as.matrix(history[paste0("Goat_",ratio_names)])))<1e-10)
  records[[length(records)+1L]] <- historic_goat
  out <- do.call(rbind,records);rownames(out) <- NULL
  stopifnot(!anyDuplicated(out[c("WindowSet","Series","EndYear")]),
    all(out$N==goat_window_size()), all(out$EndYear-out$StartYear>=(goat_window_size()-1L)))
  lm_ratio_audit(out)
}

focus_gcm_theory_colours <- theory_surface_style$colours

# Shared two-panel renderer for calibration-sized ratio diagrams.
# Year is the ending year. Each series must contain the same windows.
draw_rolling_comparison <- function(ratios, curves, kind=c("goat","weather"), cell_label=NULL) {
  kind <- match.arg(kind)
  weather <- kind == "weather"
  series <- if (weather) c("Creston","PNWNAmet") else c("Goat","Creston")
  families <- c("GEV","GNO","GPA","GLO","PE3")
  if (!all(c("Year","Series","LCV","Lskew","Lkurt") %in% names(ratios)) ||
      !setequal(unique(ratios$Series),series) ||
      anyDuplicated(ratios[c("Year","Series")]) ||
      !all(is.finite(as.matrix(ratios[c("Year","LCV","Lskew","Lkurt")])))) {
    stop("The two rolling series need one finite ratio triplet per shared ending year.")
  }
  split_series <- lapply(series, function(s) {
    d <- ratios[ratios$Series == s, , drop=FALSE]
    d[order(d$Year), , drop=FALSE]
  })
  a <- split_series[[1]]; b <- split_series[[2]]
  if (nrow(a)<2 || !identical(a$Year,b$Year) ||
      ("Years" %in% names(ratios) && !identical(as.character(a$Years),as.character(b$Years))) ||
      ("StartYear" %in% names(ratios) && !identical(a$StartYear,b$StartYear))) {
    stop("Each pair of points must use exactly the same window.")
  }
  if (!all(c("Family","Lskew","Lkurt") %in% names(curves)) ||
      !setequal(unique(curves$Family),families)) stop("Supply the five manuscript family curves.")
  curve <- lapply(families,function(f) {
    z <- unique(curves[curves$Family==f,c("Lskew","Lkurt")])
    z <- z[order(z$Lskew),]
    if (nrow(z)<3 || anyDuplicated(z$Lskew) || !all(is.finite(as.matrix(z)))) {
      stop("Expected a unique population L-kurtosis at each L-skewness for ", f)
    }
    z
  })
  # One colour scale based on actual calendar years, including gaps.
  years <- range(a$Year)
  palette <- paper_year_palette(237L)
  year_colour <- function(y) palette[1+round((length(palette)-1)*(y-years[1])/diff(years))]
  ink <- "#2A2A2A"; sub <- "#5B5B5B"; faint <- "#E4E4E4"
  family_col <- unname(theory_surface_style$colours[families])
  family_names <- c("Generalized extreme value","Generalized normal","Generalized Pareto",
                    "Generalized logistic","Pearson type III")
  gp <- grid::gpar
  tx <- function(x,y,txt,size=10,col=ink,face=1,just="left",rot=0) {
    grid::grid.text(txt,x=x,y=y,just=just,rot=rot,
      gp=gp(fontsize=size,col=col,fontface=face,fontfamily=paper_font()))
  }
  line <- function(x1,y1,x2,y2,col,width=1,lty=1) {
    grid::grid.lines(x=c(x1,x2),y=c(y1,y2),gp=gp(col=col,lwd=width,lty=lty,lineend="butt"))
  }
  symbol <- function(x,y,s,yr,endpoint=FALSE) {
    if (s=="PNWNAmet") {
      # Larger open squares surround a coincident station diamond.
      grid::grid.points(x,y,default.units="npc",pch=22,size=grid::unit(ifelse(endpoint,3.8,3.25),"mm"),
        gp=gp(col=year_colour(yr),fill=NA,lwd=ifelse(endpoint,1.85,1.45)))
    } else {
      pch <- if (s=="Goat") 21 else if (weather) 23 else 24
      grid::grid.points(x,y,default.units="npc",pch=pch,size=grid::unit(ifelse(endpoint,3.8,3.05),"mm"),
        gp=gp(col=ifelse(endpoint,ink,if(weather) "#3B3B3B" else "#636363"),
              fill=year_colour(yr),lwd=ifelse(endpoint,1.2,if(weather) .78 else .52)))
    }
  }
  # Numeric axis limits are shared on x. The second y axis includes the full
  # visible horizontal extent of every family, including GPA at low skewness.
  pad <- function(x, frac=.075) {
    r <- range(x); span <- if(diff(r)>0) diff(r) else max(abs(r[1]),.1)
    r+c(-1,1)*span*frac
  }
  xl <- pad(ratios$Lskew,.08)
  shown <- lapply(curve,function(z) {
    if (min(z$Lskew)>xl[1] || max(z$Lskew)<xl[2]) stop("Theory table does not span the data.")
    x <- sort(unique(c(xl,z$Lskew[z$Lskew>xl[1]&z$Lskew<xl[2]])))
    data.frame(x=x,y=stats::approx(z$Lskew,z$Lkurt,xout=x)$y)
  })
  yl <- list(pad(ratios$LCV,.105),pad(c(ratios$Lkurt,unlist(lapply(shown,'[[',"y"))),.075))
  scale01 <- function(x,r) (x-r[1])/diff(r)
  ticks <- function(lim,n) {
    v <- pretty(lim,n=n)
    v[v>=lim[1]-1e-9 & v<=lim[2]+1e-9]
  }
  tick_text <- function(x) formatC(ifelse(abs(x)<1e-8,0,x),format="f",digits=2)
  grid::grid.newpage()
  title <- if(weather) "August–September precipitation at Creston and the PNWNAmet cell" else
                       "Rolling L-moment ratios of Goat River low flow and Creston precipitation"
  tx(.042,.953,if(weather) "Creston and PNWNAmet" else "Goat River and Creston Aug–Sep total precipitation",12,face=2)
  line(.042,.873,.962,.873,faint,.8)
  bottom <- .302; top <- .865
  left <- c(.092,.576); right <- c(.475,.959)
  panels <- c("(a)   L-CV and L-skewness","(b)   L-kurtosis and L-skewness")
  fields <- c("LCV","Lkurt")
  for (i in seq_len(2L)) {
    tx(left[i],.890,panels[i],12.4,face=2)
    xx <- function(v) left[i]+scale01(v,xl)*(right[i]-left[i])
    yy <- function(v) bottom+scale01(v,yl[[i]])*(top-bottom)
    yt <- ticks(yl[[i]],5L)
    for(v in yt) {
      line(left[i],yy(v),right[i],yy(v),faint,.62)
      line(left[i]-.003,yy(v),left[i],yy(v),sub,.7)
      tx(left[i]-.007,yy(v),tick_text(v),8.7,sub,just="right")
    }
    for(v in ticks(xl,5L)) {
      line(xx(v),bottom,xx(v),bottom-.007,sub,.78)
      tx(xx(v),bottom-.026,tick_text(v),8.7,sub,just="centre")
    }
    line(left[i],bottom,right[i],bottom,"#919191",.85)
    line(left[i],bottom,left[i],top,"#919191",.85)
    tx((left[i]+right[i])/2,bottom-.072,"L-skewness",10.6,just="centre")
    tx(left[i]-.068,(bottom+top)/2,c("L-CV","L-kurtosis")[i],10.6,just="centre",rot=90)
    if(i==2L) for(j in seq_along(shown)) {
      z <- shown[[j]]
      grid::grid.lines(xx(z$x),yy(z$y),gp=gp(col=family_col[j],lwd=1.0,lty=paper_family_lty[families[j]],lineend="butt"))
    }
    field <- fields[i]
    # Plot the gridded series first. Station diamonds stay visible at crossings.
    for (d in list(b,a)) {
      n <- nrow(d); is_end <- seq_len(n) %in% c(1L,n)
      order <- order(is_end)
      symbol(xx(d$Lskew[order]),yy(d[[field]][order]),as.character(d$Series[1L]),
             d$Year[order],is_end[order])
    }
    # Put the four endpoint years in open spaces beside their own symbols.
    # Labelling panel (a) keeps the population curves in (b) legible.
    if (i==1L) {
      endpoints <- rbind(a[c(1L,nrow(a)),], b[c(1L,nrow(b)),])
      cloudx <- xx(ratios$Lskew); cloudy <- yy(ratios[[field]])
      offsets <- rbind(c(.019,.014),c(-.019,.014),c(.019,-.016),c(-.019,-.016),
                       c(0,.031),c(0,-.031),c(.032,0),c(-.032,0))
      used <- matrix(numeric(),0,2)
      for (k in seq_len(nrow(endpoints))) {
        positions <- sweep(offsets,2,c(xx(endpoints$Lskew[k]),yy(endpoints[[field]][k])),"+")
        penalty <- apply(positions,1,function(v) {
          dx <- abs(cloudx-v[1]); dy <- abs(cloudy-v[2])
          npoint <- sum(dx<.020 & dy<.016)
          nlabel <- if(nrow(used)) sum(abs(used[,1]-v[1])<.035 & abs(used[,2]-v[2])<.025) else 0
          outside <- v[1] < left[i]+.015 || v[1] > right[i]-.015 ||
                     v[2] < bottom+.017 || v[2] > top-.017
          100*outside+10*nlabel+npoint
        })
        v <- positions[which.min(penalty),]
        tx(v[1],v[2],as.character(endpoints$Year[k]),8,ink,face=2,just="centre")
        used <- rbind(used,v)
      }
    }
  }
  line(.042,.198,.962,.198,faint,.8)
  # Source legend and the time key occupy separate horizontal regions.
  legend_series <- if(weather) c("Creston station (ECCC)","PNWNAmet precipitation") else
                                c("Goat River five-day minimum","Creston Aug–Sep total precipitation")
  for(j in 1:2) {
    lx <- c(.052,.260)[j]
    symbol(lx,.155,series[j],mean(years))
    tx(lx+.012,.155,legend_series[j],9.8)
  }
  tx(.540,.156,"Year",9.5,face=2)
  x0 <- .681; x1 <- .957; mid <- .160
  grid::grid.raster(as.raster(matrix(palette,nrow=1)),x=(x0+x1)/2,y=mid,
    width=x1-x0,height=.014,interpolate=TRUE)
  labs <- sort(unique(c(years,ticks(years,3L))))
  if(length(labs)>2) labs <- labs[labs %in% years | (labs>years[1]+diff(years)*.11 & labs<years[2]-diff(years)*.11)]
  for(v in labs) {
    x <- x0+(x1-x0)*scale01(v,years)
    line(x,mid-.009,x,mid-.013,sub,.6)
    tx(x,.125,as.character(v),8.05,sub,just="centre")
  }
  tx(.044,.098,"Theory in (b)",9.3,face=2)
  lx <- c(.160,.342,.515,.682,.855)
  for(j in seq_along(families)) {
    line(lx[j],.101,lx[j]+.021,.101,family_col[j],1.0,paper_family_lty[families[j]])
    tx(lx[j]+.027,.102,families[j],8.9,col=family_col[j],face=2)
  }
  annotation <- if(weather) {
    if (is.null(cell_label)) "PNWNAmet precipitation at the nearest Creston cell" else cell_label
  } else "Goat River gauge 08NH004  ·  Creston climate station 1142160"
  if("StartYear" %in% names(a)) annotation <- sprintf("%s  ·  First window %d–%d  ·  Last window %d–%d",
    annotation,a$StartYear[1],a$Year[1],tail(a$StartYear,1),tail(a$Year,1))
  invisible(NULL)
}

write_rolling_comparison <- function(ratios, curves, kind, base_path, cell_label=NULL) {
  dir.create(dirname(base_path),recursive=TRUE,showWarnings=FALSE)
  draw <- function() draw_rolling_comparison(ratios,curves,kind,cell_label)
  paper_pdf(paste0(base_path,".pdf"),width=12.8,height=7.15)
  tryCatch(draw(),finally=grDevices::dev.off())
  paper_png(paste0(base_path,".png"),width=12.8,height=7.15,units="in",res=175,
    type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
  tryCatch(draw(),finally=grDevices::dev.off())
  invisible(paste0(base_path,c(".pdf",".png")))
}


focus_goat_rolling_long <- function(windows) {
  do.call(rbind, lapply(c("Goat","Creston"), function(site) {
    data.frame(Series=site, StartYear=windows$StartYear, Year=windows$EndYear,
      N=windows$WindowN, Years=windows$Years, LCV=windows[[paste0(site,"_LCV")]],
      Lskew=windows[[paste0(site,"_Lskewness")]], Lkurt=windows[[paste0(site,"_Lkurtosis")]])
  }))
}

focus_precip_pair_ratios <- function(paired) {
  # These windows start at the first complete paired station/weather season,
  # independently of the GCM archives and Goat gauge coverage.
  stopifnot(all(c("Year","Creston","PNWNAmet") %in% names(paired)),
            !anyDuplicated(paired$Year), !is.unsorted(paired$Year, strictly=TRUE),
            all(is.finite(as.matrix(paired[c("Year","Creston","PNWNAmet")]))),
            all(as.matrix(paired[c("Creston","PNWNAmet")])>=0))
  series <- c("Creston","PNWNAmet")
  rolls <- do.call(rbind,lapply(series, function(s) {
    d <- focus_rolling_traces(paired$Year, paired[[s]], s, s, "observed", "Paired seasons")
    data.frame(Series=s, StartYear=d$StartYear, Year=d$EndYear, N=d$N, Years=d$Years,
               LCV=d$LCV, Lskew=d$Lskewness, Lkurt=d$Lkurtosis)
  }))
  a <- rolls[rolls$Series=="Creston",]
  b <- rolls[rolls$Series=="PNWNAmet",]
  stopifnot(identical(a$Years,b$Years), all(a$N==goat_window_size()), nrow(a)==nrow(paired)-(goat_window_size()-1L))
  lm_ratio_audit(rolls,c("LCV","Lskew","Lkurt"))
}

focus_station_weather_rolling <- function(data_dir) {
  station <- utils::read.csv(file.path(data_dir,"SourceAnalysis","Rolling","Direct_climate_seasonal_values.csv.gz"))
  station <- station[station$Series=="Creston" & station$Predictor=="P_08_09" &
    station$CommonComplete & is.finite(station$Value), c("Year","Value")]
  grid <- utils::read.csv(file.path(data_dir,"Ellipsoids","PNWNAmet_AugSep.csv"))
  stopifnot(!anyDuplicated(station$Year), !anyDuplicated(grid$Year),
            all(is.finite(grid$Value)), all(station$Value>=0), all(grid$Value>=0))
  paired <- merge(station, grid, by="Year", suffixes=c("_Creston","_PNWNAmet"))
  names(paired) <- c("Year","Creston","PNWNAmet")
  rolls <- focus_precip_pair_ratios(paired)
  utils::write.csv(paired, file.path(data_dir,"Observed","Paired_Creston_PNWNAmet_annual_precip_mm.csv"), row.names=FALSE)
  utils::write.csv(rolls, file.path(data_dir,"Observed","Paired_Creston_PNWNAmet_calibration_window_ratios.csv"), row.names=FALSE)
  rolls
}

# Plot the same rolling estimates as the six-panel precipitation time series.
# Each input row is one series and end year. The two historical references
# appear in both scenario columns. GCMs retain the years in their own archive.
focus_trace_lmrd_plot <- function(traces, theory, out_pdf, out_png=NULL) {
  required <- c("Series","Model","Scenario","StartYear","EndYear","N","LCV","Lskewness","Lkurtosis")
  scenarios <- c("ssp245","ssp585")
  stopifnot(is.data.frame(traces), all(required %in% names(traces)),
    setequal(unique(traces$Scenario),c(scenarios,"weather","observed")),
    !anyDuplicated(traces[c("Series","EndYear")]), all(traces$N==goat_window_size()),
    all(is.finite(as.matrix(traces[c("LCV","Lskewness","Lkurtosis","EndYear")]))))
  models <- sort(unique(as.character(traces$Model[traces$Scenario %in% scenarios])),method="radix")
  stopifnot(setequal(models,goat_main_models()), all(vapply(scenarios,function(s)
    setequal(traces$Model[traces$Scenario==s],models), logical(1))))
  shapes <- setNames(c(1L,2L,6L,5L,3L,4L,8L,11L,7L)[seq_along(models)],models)
  observed <- traces[traces$Scenario=="observed",]
  weather <- traces[traces$Scenario=="weather",]
  model_points <- traces[traces$Scenario %in% scenarios,]
  stopifnot(length(unique(observed$Series))==1L,length(unique(weather$Series))==1L)
  family_colours <- theory_surface_style$colours
  family_names <- c("Generalized extreme value","Generalized normal","Generalized Pareto",
                    "Generalized logistic","Pearson type III")
  stopifnot(all(c("Family","Lskew","Lkurt") %in% names(theory)),
            setequal(unique(theory$Family),names(family_colours)))
  yr <- range(traces$EndYear)
  pal <- paper_year_palette(234L)
  norm <- function(x,r) (x-r[1])/diff(r)
  year_colour <- function(y) pal[1L+round(norm(y,yr)*(length(pal)-1L))]
  pad <- function(x,frac) {
    r <- range(x)
    r + c(-1,1)*max(diff(r),.03)*frac
  }
  xrange <- pad(traces$Lskewness,.05)
  curves <- lapply(names(family_colours), function(f) {
    v <- unique(theory[theory$Family==f,c("Lskew","Lkurt")])
    v <- v[order(v$Lskew),]
    stopifnot(!anyDuplicated(v$Lskew),all(is.finite(as.matrix(v))),
              min(v$Lskew)<=xrange[1L],max(v$Lskew)>=xrange[2L])
    xx <- sort(unique(c(xrange,v$Lskew[v$Lskew>xrange[1] & v$Lskew<xrange[2]])))
    data.frame(x=xx,y=stats::approx(v$Lskew,v$Lkurt,xout=xx)$y)
  })
  names(curves) <- names(family_colours)
  y_ranges <- list(pad(traces$LCV,.065),pad(c(traces$Lkurtosis,unlist(lapply(curves,'[[',"y"))),.055))
  ticks <- function(r,n) {
    b <- pretty(r,n)
    b[b>=r[1L] & b<=r[2L]]
  }
  gp <- grid::gpar
  ink <- "#292929"; secondary <- "#5C5C5C"; faint <- "#E5E5E5"
  tx <- function(x,y,s,size=10,col=ink,bold=FALSE,just="left",rot=0) {
    grid::grid.text(s,x=x,y=y,just=just,rot=rot,
      gp=gp(fontfamily=paper_font(),fontsize=size,fontface=if(bold)2L else 1L,col=col))
  }
  line <- function(x,y,col,lwd=1,lty=1) {
    grid::grid.lines(x,y,default.units="npc",gp=gp(col=col,lwd=lwd,lty=lty,lineend="butt"))
  }
  point <- function(x,y,marker,sz,edge,bg=NA,lwd=1) {
    grid::grid.points(x,y,pch=marker,size=grid::unit(sz,"mm"),default.units="npc",
                      gp=gp(col=edge,fill=bg,lwd=lwd,linejoin="round",lineend="round"))
  }
  reference <- function(x,y,kind,colour) {
    if (kind=="observed") {
      point(x,y,23L,2.72,"white","white",1.42)
      point(x,y,23L,2.58,ink,colour,.82)
    } else {
      point(x,y,22L,3.40,"white",NA,2.65)
      point(x,y,22L,3.40,"#454545",NA,1.97)
      point(x,y,22L,3.40,colour,NA,1.05)
    }
  }
  span <- function(d) paste(range(d$EndYear),collapse="–")
  fmt <- function(n) formatC(ifelse(abs(n)<1e-10,0,n),format="f",digits=2)
  draw <- function() {
    grid::grid.newpage()
    tx(.045,.959,"Creston precipitation",12,bold=TRUE)
    line(c(.045,.963),c(.891,.891),faint,.85)
    left <- c(.081,.563); right <- c(.464,.946)
    bottom <- c(.554,.231); top <- c(.803,.480)
    sh <- c("SSP2–4.5","SSP5–8.5")
    rows <- c("LCV","Lkurtosis")
    for (j in 1:2) {
      tx(left[j],.856,sh[j],15,bold=TRUE)
      d <- model_points[model_points$Scenario==scenarios[j],]
      for(i in 1:2) {
        xx <- function(x) left[j]+norm(x,xrange)*(right[j]-left[j])
        yy <- function(y) bottom[i]+norm(y,y_ranges[[i]])*(top[i]-bottom[i])
        field <- rows[i]; ylab <- c("L-CV","L-kurtosis")[i]
        panel_label <- sprintf("(%s)  %s",letters[2L*(i-1L)+j],ylab)
        tx(left[j],top[i]+.019,panel_label,10.5,bold=TRUE)
        for(v in ticks(y_ranges[[i]],5)) {
          line(c(left[j],right[j]),rep(yy(v),2),faint,.64)
          line(c(left[j]-.003,left[j]),rep(yy(v),2),secondary,.67)
          tx(left[j]-.006,yy(v),fmt(v),8.25,secondary,just="right")
        }
        for(v in ticks(xrange,8)) {
          line(rep(xx(v),2),c(bottom[i]-.005,bottom[i]),secondary,.68)
          tx(xx(v),bottom[i]-.014,fmt(v),8.0,secondary,just="centre")
        }
        line(c(left[j],right[j]),rep(bottom[i],2L),"#939393",.85)
        line(rep(left[j],2L),c(bottom[i],top[i]),"#939393",.85)
        if(i==2L) {
          tx(mean(c(left[j],right[j])),bottom[i]-.039,"L-skewness",10.4,just="centre")
          for(f in names(curves)) {
            z <- curves[[f]]
            line(xx(z$x),yy(z$y),family_colours[f],1.0,paper_family_lty[f])
            tx(right[j]+.004, yy(tail(z$y,1)),f,7.65,family_colours[f],bold=TRUE)
          }
        }
        for (m in models) {
          v <- d[d$Model==m,]
          edge <- grDevices::adjustcolor(year_colour(v$EndYear),alpha.f=.68)
          point(xx(v$Lskewness), yy(v[[field]]),shapes[[m]],1.82,edge,NA,.91)
        }
        reference(xx(weather$Lskewness),yy(weather[[field]]),"weather",year_colour(weather$EndYear))
        reference(xx(observed$Lskewness),yy(observed[[field]]),"observed",year_colour(observed$EndYear))
      }
    }
    line(c(.045,.962),c(.171,.171),faint,.85)
    # The reference series and year key serve both columns.
    reference(.052,.150,"observed",year_colour(mean(range(observed$EndYear))))
    tx(.063,.150,paste0("Creston station (ECCC)  ",span(observed)),9.7,bold=TRUE)
    reference(.311,.150,"weather",year_colour(mean(range(weather$EndYear))))
    tx(.324,.150,paste0("PNWNAmet cell  ",span(weather)),9.7,bold=TRUE)
    tx(.582,.150,"Year",9.6,bold=TRUE)
    bar <- c(.707,.955)
    grid::grid.raster(as.raster(matrix(pal,nrow=1)),x=mean(bar),y=.153,width=diff(bar),
                      height=.010,interpolate=TRUE)
    yt <- sort(unique(c(yr,ticks(yr,4L))))
    yt <- yt[yt %in% yr | (yt>yr[1]+diff(yr)*.11 & yt<yr[2]-diff(yr)*.11)]
    for(t in yt) {
      pos <- bar[1]+norm(t,yr)*diff(bar)
      line(rep(pos,2),c(.147,.143),secondary,.6)
      tx(pos,.131,as.character(t),7.9,secondary,just="centre")
    }
    gx <- seq(.193,.905,length.out=5)
    tx(.045,.111,"CanDCS-M6 model",9.35,bold=TRUE)
    for(k in seq_along(models)) {
      x <- gx[(k-1L)%%5L+1L]; y <- .112-((k-1L)%/%5L)*.026
      point(x,y,shapes[[models[k]]],2.75,"#5D5D5D",NA,1.15)
      tx(x+.010,y,models[k],8.85)
    }
    tx(.045,.052,"Distribution family",9.35,bold=TRUE)
    fx <- c(.190,.391,.565,.696,.876)
    for(k in seq_along(family_colours)) {
      x <- fx[k]; co <- family_colours[k]
      line(c(x,x+.017),c(.053,.053),co,1.0,paper_family_lty[names(family_colours)[k]])
      tx(x+.022,.054,names(family_colours)[k],8.65,co,bold=TRUE)
    }
  }
  export <- function(path,device) {
    dir.create(dirname(path),showWarnings=FALSE,recursive=TRUE)
    device(path)
    tryCatch(draw(), finally=grDevices::dev.off())
  }
  width <- 13.45; height <- 10.3
  export(out_pdf,function(path) {
    paper_pdf(path,width=width,height=height)
  })
  if(!is.null(out_png)) export(out_png,function(path) {
    paper_png(path,width=width,height=height,units="in",res=180,
                   type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
  })
  invisible(out_pdf)
}


# Self-contained browser view of the same paired and projected seasonal ratio estimates.
focus_trace_lmrd_viewer <- function(traces, theory, out_html) {
  model <- !traces$Scenario %in% c("observed","weather")
  ids <- sort(unique(traces$Model[model]),method="radix")
  seasons <- unique(traces[c("StartYear","EndYear","Years")])
  ix <- match(traces$Years,seasons$Years)
  points <- data.frame(
    series=ifelse(model,traces$Model,ifelse(traces$Scenario=="observed","Creston","PNWNAmet")),
    scenario=traces$Scenario,window=ix-1L,skew=traces$Lskewness,cv=traces$LCV,kurt=traces$Lkurtosis)
  stopifnot(setequal(ids,goat_main_models()),all(traces$N==goat_window_size()),!anyNA(ix),!anyDuplicated(seasons$Years))
  curves <- unique(theory[c("Family","Lskew","Lkurt")])
  families <- c("GEV","GNO","GPA","GLO","PE3")
  curves <- lapply(setNames(families,families),function(f) {
    s <- curves[curves$Family==f,c("Lskew","Lkurt")]
    unname(as.matrix(s[order(s$Lskew),]))
  })
  pal <- paper_year_palette(234L)
  json <- jsonlite::toJSON(list(models=ids,windows=seasons,points=points,curves=curves,palette=pal),
    dataframe="rows", digits=13,auto_unbox=TRUE,na="null")
  heading <- goat_window_label(r"---(<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Creston precipitation | Rolling L-moment ratio diagrams</title>
<style>
*{box-sizing:border-box}body{font:15px/1.45 "LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif;color:#1c3339;margin:0;background:#fafbf9}main{max-width:1190px;margin:auto;padding:25px 30px 35px;background:white;min-height:100vh}h1{font-size:clamp(22px,3vw,33px);margin:0 0 .32em;line-height:1.2}p{margin:.4em 0 .8em}fieldset{border:0;padding:0;margin:0;display:flex;align-items:end;flex-wrap:wrap;gap:12px 24px}label{display:flex;flex-direction:column;gap:3px;font-size:13px;font-weight:600}select{font:inherit;background:white;color:inherit;border:1px solid #9caca8;border-radius:4px;padding:6px 8px}input[type=range]{width:230px;accent-color:#00766c}header,nav{padding-bottom:12px}nav{padding-top:12px;border-top:1px solid #cad6d3}.key{display:flex;flex-wrap:wrap;align-items:center;gap:4px 15px;font-size:12px;color:#344e52;margin:4px 0 7px}.item{display:inline-flex;align-items:center;gap:3px;white-space:nowrap}.item svg{height:16px;width:16px}.bar{display:inline-block;width:125px;height:8px;margin:0 2px}.layout{display:grid;grid-template-columns:1fr 1fr;gap:5px 15px}.chart{width:100%;height:auto;display:block}.chart text{font-family:"LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif}.box{padding:9px 12px;background:#f0f5f3;border-left:3px solid #35837a;font-size:13px;min-height:36px}.fine{font-size:12px;color:#435c60}.range[hidden]{display:none}button{cursor:pointer}@media(max-width:680px){main{padding:15px 8px}.layout{gap:2px 0}.key{gap:4px 9px}fieldset{gap:8px}select{max-width:97vw}}
</style><main><header><h1>August–September precipitation at Creston</h1><p>Rolling L-moment ratios for 40-season windows. Colour identifies the final season. Select a point to see its values and window dates.</p></header>
<nav aria-label="Plot settings"><fieldset><label>Series<select id="members"><option value="all">Station, PNWNAmet and all candidate GCMs</option><option value="reference">Station and PNWNAmet only</option></select></label>
<label>Windows<select id="period"><option value="all">All end years</option><option value="common">End years shared by every source</option><option value="year">One end year</option></select></label>
<label id="rangebox" class="range" hidden>Year <output id="yearOut"></output><input id="year" aria-label="Year" type="range" min="0" step="1"></label></fieldset></nav>
<div class="key" id="sourcekey"></div><div class="key" id="yearkey"></div><div class="layout" id="panels"></div><div class="key" id="familykey"></div><div id="readout" class="box" aria-live="polite">Select a point for the source, dates and three ratios.</div><p class="fine">The station and PNWNAmet use complete measured seasons. GCM windows match the station through 2023. Later endpoints use 40 consecutive model years. Each column repeats the same two reference records.</p></main><script type="application/json" id="data">)---")
  body <- r"---(</script><script>
'use strict';
const data=JSON.parse(document.getElementById('data').textContent), get=id=>document.getElementById(id);
const years=[...new Set(data.windows.map(w=>w.EndYear))].sort((a,b)=>a-b);
const observations=['Creston','PNWNAmet'];const fullTitles={Creston:'Creston station',PNWNAmet:'PNWNAmet grid cell'};
const familyInk={GEV:'#A2533C',GNO:'#795496',GPA:'#A07510',GLO:'#477087',PE3:'#647539'};
const shapes=['M0,-3.2L3.2,0L0,3.2L-3.2,0Z','M-2.8,-2.8H2.8V2.8H-2.8Z','M0,-2.6A2.6,2.6 0 1 0 .001,-2.6Z','M0,-3L3,2.5H-3Z','M0,3L3,-2.5H-3Z','M0,-3L3,0L0,3L-3,0Z','M0,-3V3M-3,0H3','M-2.6,-2.6L2.6,2.6M-2.6,2.6L2.6,-2.6','M0,-3V3M-3,0H3M-2.3,-2.3L2.3,2.3M-2.3,2.3L2.3,-2.3','M0,-3L3,2H-3ZM0,3L3,-2H-3Z','M-2.7,-2.7H2.7V2.7H-2.7ZM-2.7,-2.7L2.7,2.7M-2.7,2.7L2.7,-2.7'];
const series=[...observations,...data.models]; const svgNS='http://www.w3.org/2000/svg';
const el=(tag,attrs={})=>{const x=document.createElementNS(svgNS,tag);for(const [k,v] of Object.entries(attrs))x.setAttribute(k,v);return x};
const svgText=(g,text,x,y,options={})=>{const item=el('text',{x,y,fill:'#284147','font-size':12,...options});item.textContent=text;g.append(item);return item};
const colour=y=>data.palette[Math.round((y-years[0])/(years.at(-1)-years[0])*(data.palette.length-1))];
function glyph(name,x,y,color,scale=1.0){const i=series.indexOf(name);const open=i>0;
 return el('path',{d:shapes[i],transform:'translate('+x+' '+y+') scale('+scale+')',fill:open?(i===1?'white':'none'):color,stroke:i===0?'#122e36':color,'stroke-width':i<2?1.1:.88});}
for(const id of data.models)get('members').add(new Option(id+' with references',id));
get('year').max=years.length-1;get('year').value=years.indexOf(2023);
function keys(){
 const selected=get('members').value; get('sourcekey').replaceChildren();
 for(const id of series.filter(id=>observations.includes(id)||selected==='all'||selected===id)){
 const span=document.createElement('span');span.className='item';const ico=el('svg',{viewBox:'-6 -6 12 12'});ico.append(glyph(id,0,0,'#4c7171',1.15));span.append(ico,document.createTextNode(fullTitles[id]||id));get('sourcekey').append(span);}
}
const bar=document.createElement('span');bar.className='bar';bar.style.background='linear-gradient(to right,'+data.palette.filter((_,i)=>i%8===0).join(',')+')';get('yearkey').append('Year   '+years[0],bar,''+years.at(-1));
for(const [name,ink] of Object.entries(familyInk)){const it=document.createElement('span');it.style.color=ink;it.textContent='━ '+name;get('familykey').append(it);}
const commonSets={};for(const p of data.points){const y=data.windows[p.window].EndYear;(commonSets[y]??=new Set()).add(p.scenario+':'+p.series);}
const scenarios=['ssp245','ssp585'];const dims={cv:[.18,.42,.05],kurt:[-.025,.31,.05],skew:[-.065,.38,.05]};
const scLabel={ssp245:'SSP2–4.5',ssp585:'SSP5–8.5'};
function pointText(p){const w=data.windows[p.window];return (fullTitles[p.series]||p.series)+(scLabel[p.scenario]?' · '+scLabel[p.scenario]:'')+'   |   '+w.StartYear+'–'+w.EndYear+' ('+w.Years.split(' ').length+' complete seasons)   |   L-CV '+p.cv.toFixed(3)+' · L-skewness '+p.skew.toFixed(3)+' · L-kurtosis '+p.kurt.toFixed(3);}
function draw(){
 const selected=get('members').value,mode=get('period').value,yr=years[+get('year').value];
 get('rangebox').hidden=mode!=='year';get('yearOut').textContent=yr;keys();get('panels').replaceChildren();
 get('readout').textContent='Select a point for the source, dates and three ratios.';
 for(const field of ['cv','kurt']) for(const sc of scenarios){const g=el('svg',{class:'chart',viewBox:'0 0 510 287',role:'group','aria-label':scLabel[sc]+' '+field});get('panels').append(g);
 const x0=60,x1=494,y0=37,y1=235,xrange=dims.skew,ylim=dims[field];
 const X=v=>x0+(v-xrange[0])/(xrange[1]-xrange[0])*(x1-x0),Y=v=>y1-(v-ylim[0])/(ylim[1]-ylim[0])*(y1-y0);
 const line=(xa,ya,xb,yb,c)=>g.append(el('line',{x1:xa,y1:ya,x2:xb,y2:yb,stroke:c}));
 const label=field==='cv'?'L-CV':'L-kurtosis';
 svgText(g,scLabel[sc]+'   ·   '+label+' and L-skewness',x0,20,{'font-size':15,'font-weight':650});
 for(let k=Math.ceil(ylim[0]/ylim[2]);k*ylim[2]<ylim[1]+1e-10;k++){const v=k*ylim[2];line(x0,Y(v),x1,Y(v),'#e1e8e6');svgText(g,v.toFixed(2),x0-6,Y(v)+4,{'text-anchor':'end','font-size':10});}
 line(x0,y0,x0,y1,'#9dadaa');line(x0,y1,x1,y1,'#9dadaa');
 for(let k=Math.ceil(xrange[0]/xrange[2]);k*xrange[2]<xrange[1];k++){const v=k*xrange[2];svgText(g,v.toFixed(2),X(v),y1+17,{'text-anchor':'middle','font-size':10});}
 svgText(g,'L-skewness',(x0+x1)/2,276,{'text-anchor':'middle'});svgText(g,label,0,0,{transform:'translate(16 '+((y0+y1)/2)+') rotate(-90)','text-anchor':'middle'});
 const key='clip-'+sc+field,defs=el('defs'),clip=el('clipPath',{id:key});clip.append(el('rect',{x:x0,y:y0,width:x1-x0,height:y1-y0}));defs.append(clip);g.append(defs);const layer=el('g',{'clip-path':'url(#'+key+')'});g.append(layer);
 if(field==='kurt') for(const [f,pts] of Object.entries(data.curves)){const path=pts.map((p,i)=>(i?'L':'M')+X(p[0]).toFixed(2)+','+Y(p[1]).toFixed(2)).join(' ');layer.append(el('path',{d:path,fill:'none',stroke:familyInk[f],'stroke-width':1.3}));}
 const chosen=data.points.filter(p=>{const y=data.windows[p.window].EndYear;
 return (observations.includes(p.series)||(p.scenario===sc&&(selected==='all'||selected===p.series)))&&
 (mode==='common'?commonSets[y].size===(2+2*data.models.length):mode==='year'?y===yr:true);}).sort((a,b)=>+observations.includes(a.series)-(+observations.includes(b.series))||(a.series==='Creston')-(b.series==='Creston'));
 for(const p of chosen){const obs=observations.includes(p.series),w=data.windows[p.window],item=glyph(p.series,X(p.skew),Y(p[field]),colour(w.EndYear),obs?1.38:mode==='year'?1.3:.85);
 item.setAttribute('opacity',obs||mode==='year'?1:selected==='all'?.53:.9);const title=el('title');title.textContent=pointText(p);item.append(title);item.addEventListener('click',()=>{get('readout').textContent=pointText(p)+'   |   Years: '+w.Years});layer.append(item);}
 }
}
get('period').onchange=draw;get('members').onchange=draw;get('year').oninput=draw;draw();
</script></html>)---"
  writeLines(enc2utf8(c(heading, as.character(json), body)), out_html, useBytes=TRUE)
  invisible(out_html)
}

# Compare an early station baseline, gridded weather and individual model
# archives to a single later Creston target using raw August–September totals.
creston_precipitation_series <- function(data_dir) {
  read_input <- function(path) {
    utils::read.csv(file.path(data_dir, path), stringsAsFactors = FALSE)
  }
  station <- read_input("SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz")
  station <- subset(station, Series == "Creston" & Predictor == "P_08_09" &
                      CommonComplete & is.finite(Value), select = c(Year, Value))
  weather <- read_input("Ellipsoids/PNWNAmet_AugSep.csv")
  models <- read_input("Future/Future_annual_source_values.csv")
  models <- models[models$Scenario %in% c("ssp245", "ssp585"), ]
  keys <- unique(models[c("Series", "Model", "Scenario", "Realization")])
  keys <- keys[order(keys$Model, keys$Scenario), ]
  if (anyNA(keys) || anyDuplicated(keys$Series) || anyDuplicated(keys[c("Model", "Scenario")]) ||
      nrow(keys) != 2L*length(goat_main_models()) || !setequal(unique(keys$Model),goat_main_models()) ||
      any(table(keys$Model, keys$Scenario) != 1L)) {
    stop("Expected one realization per candidate model in each of the two archives.")
  }

  series <- function(x, id, source, model, scenario, realization = "") {
    if (anyNA(x$Year) || any(x$Year != floor(x$Year)) || anyDuplicated(x$Year))
      stop("Duplicated, missing or invalid season year in ", id)
    x <- x[is.finite(x$Value), c("Year", "Value")]
    if (!nrow(x) || any(x$Value < 0)) stop("Invalid precipitation totals for ", id)
    x <- x[order(x$Year), ]
    data.frame(Series = id, Source = source, Model = model, Scenario = scenario,
               Realization = realization, Year = as.integer(x$Year), Value = x$Value,
               stringsAsFactors = FALSE)
  }
  observed <- series(station, "Observed", "Creston", "Creston", "observed")
  gridded <- series(weather, "Weather", "PNWNAmet", "PNWNAmet", "weather")
  candidates <- list(Observed = observed, Weather = gridded)
  for (i in seq_len(nrow(keys))) {
    key <- keys[i, ]
    x <- models[models$Series == key$Series, c("Year", "AugSep_mm")]
    names(x)[2L] <- "Value"
    candidates[[key$Series]] <- series(x, key$Series, "GCM", key$Model,
                                       key$Scenario, key$Realization)
  }
  candidates
}

# Include only complete seasons shared by the station, the weather cell and all GCMs.
creston_size_calendar <- function(candidates, n, end_year = 2012L) {
  common <- sort(Reduce(intersect, lapply(candidates, function(x) x$Year)))
  early <- head(candidates$Observed$Year, n)
  late <- tail(common[common <= end_year], n)
  if (length(early) != n || length(late) != n || max(late) != end_year) {
    stop("Insufficient complete seasons for a ", n, "-season comparison ending in ", end_year)
  }
  overlap <- intersect(early, late)
  design <- data.frame(N = n, EarlyFirst = min(early), EarlyLast = max(early),
                       LateFirst = min(late), LateLast = max(late), SharedYears = length(overlap),
                       OverlapYears = paste(overlap, collapse = " "), Eligible = max(early) < min(late))
  list(early = early, late = late, design = design)
}

creston_size_score <- function(candidates, calendar, directions) {
  early <- calendar$early
  late <- calendar$late
  n <- length(early)
  observed <- candidates$Observed
  if (!calendar$design$Eligible) stop("Early and late station samples must be disjoint.")
  years <- data.frame(Period = rep(c("Early", "Late"), each = n),
                      SeasonInPeriod = rep(seq_len(n), times = 2L), Year = c(early, late))
  samples <- lapply(candidates, function(x) x[match(late, x$Year), , drop = FALSE])
  baseline <- observed[match(early, observed$Year), , drop = FALSE]
  baseline$Series <- "Baseline"
  baseline$Scenario <- "baseline"
  samples <- append(samples, list(Baseline = baseline), after = 1L)
  annual <- do.call(rbind, unname(samples))

  get_moments <- function(x) {
    m <- historical$ms_ratio_moments(x$Value)
    m$geometry <- historical$ms_ratio_region(m$center, m$cov)
    if (is.null(m$geometry)) stop("Non-estimable uncertainty region for ", x$Series[1L])
    m
  }
  moments <- lapply(samples, get_moments)
  reference <- moments[["Observed"]]
  scores <- do.call(rbind, lapply(names(samples), function(id) {
    sample <- samples[[id]]
    m <- moments[[id]]
    S <- m$cov
    overlap <- historical$ms_hist_regional_overlap(reference$geometry, m$geometry, directions)
    distance <- sqrt(stats::mahalanobis(m$center, reference$center, reference$cov))
    data.frame(sample[1L, c("Series", "Source", "Model", "Scenario", "Realization")],
               First = min(sample$Year), Last = max(sample$Year), N = nrow(sample),
               L1 = mean(sample$Value), LCV = m$center[1L], Lskew = m$center[2L],
               Lkurt = m$center[3L], Cov22 = S[1L, 1L], Cov23 = S[1L, 2L],
               Cov24 = S[1L, 3L], Cov33 = S[2L, 2L], Cov34 = S[2L, 3L],
               Cov44 = S[3L, 3L], J50 = overlap$jaccard[1L], J95 = overlap$jaccard[2L],
               D = as.numeric(distance), row.names = NULL)
  }))
  row.names(scores) <- row.names(annual) <- NULL
  list(scores = scores, annual = annual, years = years)
}

write_creston_size_tables <- function(result, out_dir, prefix) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(result)) {
    utils::write.csv(result[[name]], file.path(out_dir, paste0(prefix, name, ".csv")),
                     row.names = FALSE, na = "")
  }
  invisible(result)
}

# Historical manuscript comparison and annual CSVs retain their original schema.
focus_precip_holdout40 <- function(data_dir, out_dir) {
  candidates <- creston_precipitation_series(data_dir)
  calendar <- creston_size_calendar(candidates, goat_window_size())
  result <- creston_size_score(candidates, calendar, historical$ms_hist_regional_directions())
  write_creston_size_tables(result, out_dir, "Creston_calibration_window_")
}

focus_creston_size <- function(data_dir, out_dir) {
  candidates <- creston_precipitation_series(data_dir)
  sizes <- sort(unique(c(20L,25L,30L,35L,40L,45L,49L,50L,goat_window_size())))
  calendars <- lapply(sizes, function(n) creston_size_calendar(candidates, n))
  design <- do.call(rbind, lapply(calendars, "[[", "design"))
  directions <- historical$ms_hist_regional_directions()
  by_size <- lapply(calendars[design$Eligible], function(calendar) {
    x <- creston_size_score(candidates, calendar, directions)
    x$annual$N <- x$years$N <- calendar$design$N
    x
  })
  join <- function(name) do.call(rbind, lapply(by_size, "[[", name))
  result <- list(scores = join("scores"), annual = join("annual"), years = join("years"), design = design)
  write_creston_size_tables(result, out_dir, "Creston_size_")
}

focus_holdout40_plots <- function(analysis, theory, out_pdf, out_png=NULL) {
  scores <- analysis$scores
  ratio <- c("LCV","Lskew","Lkurt")
  cov_names <- c("Cov22","Cov23","Cov24","Cov33","Cov34","Cov44")
  reference_ids <- c("Observed","Baseline","Weather")
  stopifnot(all(c("Series","Source","Model","Scenario","First","Last","N",ratio,cov_names,
                  "J50","J95","D") %in% names(scores)),all(scores$N==goat_window_size()),
            !anyDuplicated(scores$Series))
  references <- scores[scores$Source!="GCM",,drop=FALSE]
  stopifnot(nrow(references)==length(reference_ids),
            setequal(references$Series,reference_ids))
  goat_assert_members(scores[scores$Source=="GCM",,drop=FALSE])
  palette <- focus_trace_palette
  # Each scenario panel contains one row per retained model and the three
  # shared reference series. Derive this count from the validated roster.
  expected_panel_rows <- length(goat_main_models())+length(reference_ids)
  families <- theory_surface_style$colours
  ink <- "#2B2B2B"
  quiet <- "#636363"
  fade <- function(col,opacity) grDevices::adjustcolor(unname(col),alpha.f=opacity)
  covariance <- function(row) {
    entries <- unlist(row[cov_names],use.names=FALSE)
    matrix(entries[c(1,2,3,2,4,5,3,5,6)],3,3)
  }
  tx <- function(x,y,s,sz=10,col=ink,bold=FALSE,adj=0,rot=0) {
    graphics::text(x,y,s,cex=sz/12,font=if(bold)2 else 1,col=col,adj=c(adj,.5),srt=rot)
  }
  line <- function(x1,y1,x2,y2,col="#DDDDDD",w=.7)graphics::segments(x1,y1,x2,y2,col=col,lwd=w)
  axis_limits <- function(rows) {
    m <- as.matrix(rows[ratio])
    extent <- sqrt(stats::qchisq(.95,3)*as.matrix(rows[c("Cov22","Cov33","Cov44")]))
    l <- apply(m-extent,2,min);h <- apply(m+extent,2,max)
    rbind(l-.045*(h-l),h+.045*(h-l))
  }
  ssp <- c("ssp245","ssp585")
  archive_names <- c("SSP2-4.5","SSP5-8.5")
  camera <- rbind(c(.24,.65,0),c(-.23,.06,-.64))
  theory_lines <- lapply(names(families),function(f) {
    k <- unique(theory[theory$Family==f,c("Lskew","Lkurt")])
    stopifnot(nrow(k)>20)
    k[order(k$Lskew),]
  })
  names(theory_lines) <- names(families)

  plot_panel <- function(g,level,limits,x,y,w,h) {
    lower <- limits[1,]; span <- limits[2,]-lower
    normalized <- function(v)sweep(sweep(as.matrix(v),2,lower,"-"),2,span,"/")
    map <- function(m)sweep(sweep(m,2,c(w,h),"*"),2,c(x+w*.09,y+h*.89),"+")
    project <- function(v)map(as.matrix(v)%*%t(camera))
    cv <- c(1,0,0); sk <- c(0,1,0); ku <- c(0,0,1)
    for(j in 1:3) {
      ticks <- pretty(limits[,j],n=if(j==1L) 3L else 5L)
      for(tick in ticks[ticks>lower[j] & ticks<limits[2,j]]) {
        t <- (tick-lower[j])/span[j]
        at <- switch(j,sk+cv*t,sk*t,ku*t)
        q <- project(matrix(at,1))
        s <- sub("^-0.00$","0.00",sprintf("%.2f",tick))
        if(j==1)tx(q[1]+5,q[2]+4,s,8.1,quiet)
        if(j==2)tx(q[1],q[2]+10,s,8.1,quiet,adj=.5)
        if(j==3)tx(q[1]-6,q[2],s,8.1,quiet,adj=1)
      }
    }
    axis_name <- c("L-CV","L-skewness","L-kurtosis")
    p <- project(matrix(sk*.46,1));tx(p[1],p[2]+27,axis_name[2],10.3,ink,TRUE,.5)
    p <- project(matrix(sk+cv*.56,1));tx(p[1]+20,p[2]+27,axis_name[1],10.0,ink,TRUE,.5)
    p <- project(matrix(ku*.46,1));tx(p[1]-53,p[2],axis_name[3],10.1,ink,TRUE,.5,90)
    for(f in names(families)) {
      v <- theory_lines[[f]]
      clip <- c(max(lower[2],min(v$Lskew)),min(limits[2,2],max(v$Lskew)))
      if(clip[1]>=clip[2])next
      skew <- sort(unique(c(clip,v$Lskew[v$Lskew>clip[1] & v$Lskew<clip[2]])))
      kurt <- approx(v$Lskew,v$Lkurt,xout=skew)$y
      for(bound in limits[,3]) {
        lo <- head(kurt,-1); hi <- tail(kurt,-1)
        i <- which((lo-bound)*(hi-bound)<0)
        if(length(i)) {
          skew <- sort(unique(c(skew,skew[i]+(skew[i+1]-skew[i])*(bound-lo[i])/(hi[i]-lo[i]))))
          kurt <- approx(v$Lskew,v$Lkurt,xout=skew)$y
        }
      }
      mid <- (head(kurt,-1)+tail(kurt,-1))/2
      keep <- which(mid>=lower[3]&mid<=limits[2,3])
      if(!length(keep))next
      cv_range <- range(theory$LCV)
      for(k in split(keep,cumsum(c(TRUE,diff(keep)!=1)))) {
        k <- c(k,tail(k,1)+1); far <- rev(k)
        p <- rbind(cbind(max(cv_range[1],lower[1]),skew[k],kurt[k]),
                   cbind(min(cv_range[2],limits[2,1]),skew[far],kurt[far]))
        graphics::polygon(project(normalized(p)),col=fade(families[f],theory_surface_style$alpha),border=NA)
      }
    }
    paper_lmr_box(project)
    roles <- ifelse(g$Source=="GCM","model",tolower(g$Series))
    covariances <- lapply(seq_len(nrow(g)),function(i) covariance(g[i,,drop=FALSE]))
    orb_draw(as.matrix(g[ratio]),covariances,level,roles,g$Model,g$Scenario,
             lower,span,camera,map,w,h)
  }


  obs <- scores[scores$Series=="Observed",]
  early <- scores[scores$Series=="Baseline",]
  stopifnot(nrow(obs)==1L,nrow(early)==1L,early$Last < obs$First,
            all(scores$First[scores$Series!="Baseline"]==obs$First),
            all(scores$Last[scores$Series!="Baseline"]==obs$Last))
  period <- function(s) sprintf("%d–%d",s$First,s$Last)
  pct <- function(v) ifelse(v>0 & v<.05,"<0.1",sprintf("%.1f",v))
  score_row <- function(q,x,y) {
    stopifnot(nrow(q)==1L)
    strings <- c(pct(q$J50),pct(q$J95),sprintf("%.2f",q$D))
    for(k in 1:3)tx(x[k],y,strings[k],10.7,ink,adj=1)
  }
  metric_heads <- function(x,y) {
    for(k in 1:3)tx(x[k],y,c("J50 (%)","J95 (%)","D")[k],9.9,quiet,TRUE,1)
  }
  shell_key <- function(x,y,key,label) {
    role <- tolower(key)
    style <- orb_style(role)
    graphics::segments(x,y,x+27,y,col=style$ink,lwd=style$rim_lwd,lty=style$lty)
    graphics::points(x+13.5,y,pch=style$pch,col=style$marker_col,bg=style$marker_bg,
                     cex=style$marker_cex,lwd=style$marker_lwd)
    tx(x+35,y,label,11.1,ink,TRUE)
  }
  draw <- function(){
    graphics::par(mar=rep(0,4),oma=rep(0,4),family=paper_font(),cex=1,xaxs="i",yaxs="i",
                  xpd=FALSE,lend="round",ljoin="round")
    graphics::plot.new()
    graphics::plot.window(c(0,1540),c(960,0))
    tx(32,34,"Historical Creston precipitation",14,ink,TRUE)
    line(32,90,1509,90,"#D7D7D7",.9)
    limits <- axis_limits(scores)
    grid_x <- c(31,477)
    for(j in seq_along(ssp)) {
      x <- grid_x[j]
      tx(x,123,archive_names[j],15.8,ink,TRUE)
      for(k in 1:2) {
        y <- c(159,499)[k]
        lev <- c(.50,.95)[k]
        tx(x,y,sprintf("(%s)   %d%% joint ellipsoids",letters[2*(k-1)+j],round(100*lev)),12.0,ink,TRUE)
        rows <- scores[scores$Source!="GCM"|scores$Scenario==ssp[j],]
        stopifnot(nrow(rows)==expected_panel_rows,
                  setequal(rows$Model[rows$Source=="GCM"],names(palette)),
                  setequal(rows$Series[rows$Source!="GCM"],reference_ids))
        plot_panel(rows,lev,limits,x+18,y+17,410,270)
      }
    }
    line(916,111,916,805,"#E7E7E7",.7)
    tx(941,123,"Agreement with late Creston",14.5,ink,TRUE)
    axes <- list(c(1128,1244),c(1256,1372),c(1384,1507))
    caps <- c(100,100,max(1,max(pretty(c(0,max(scores$D)),n=3L))))
    labels <- c("J50 (%)","J95 (%)","D")
    for(k in 1:3){
      x<-axes[[k]];tx(mean(x),157,labels[k],10.7,ink,TRUE,.5)
      tx(mean(x),178,paste0("0–",format(caps[k],trim=TRUE)),8.4,quiet,adj=.5)
    }
    rows <- c("Baseline","Weather",names(palette))
    for(i in seq_along(rows)){
      id<-rows[i];y<-213+(i-1L)*50
      if(i<=2L){
        q<-scores[scores$Series==id,,drop=FALSE];col<-orb_style(tolower(id))$ink[1L]
        shell_key(944,y,id,c("Early Creston","PNWNAmet")[i])
      }else{
        q<-scores[scores$Model==id & scores$Scenario %in% ssp,,drop=FALSE]
        q<-q[match(ssp,q$Scenario),,drop=FALSE];col<-palette[id]
        graphics::segments(944,y,965,y,col=col,lwd=1.3)
        tx(975,y,id,10.4,ink)
      }
      stopifnot(nrow(q)==(if(i<=2L)1L else 2L))
      for(k in 1:3){
        x<-axes[[k]];val<-q[[c("J50","J95","D")[k]]]
        line(x[1L],y,x[2L],y,"#E1E1E1",.55)
        for(h in seq_along(val)){
          yy<-y+if(length(val)==2L)c(-5,5)[h] else 0
          end<-x[1L]+diff(x)*val[h]/caps[k]
          if(val[h]>0)graphics::rect(x[1L],yy-2.5,end,yy+2.5,col=if(h==1L)col else "white",border=col,lwd=.7)
          else graphics::points(x[1L],yy,pch=if(h==1L)16L else 1L,col=col,cex=.36)
        }
      }
    }
    graphics::rect(945,780,968,789,col="gray35",border="gray35",lwd=.7)
    tx(977,785,"SSP2-4.5",10.4,ink)
    graphics::rect(1104,780,1127,789,col="white",border="gray35",lwd=.7)
    tx(1136,785,"SSP5-8.5",10.4,ink)
    line(32,821,1508,821)
    shell_key(33,851,"Observed",paste("Late Creston",period(obs)))
    shell_key(367,851,"Baseline",paste("Early Creston",period(early)))
    shell_key(714,851,"Weather","PNWNAmet")
    tx(33,889,"Theoretical surfaces",10.6,quiet,TRUE)
    for(i in seq_along(families)) {
      x <- 220+(i-1)*91
      graphics::polygon(x+c(0,6,20,14),889+c(5,-5,-5,5),border=NA,col=fade(families[i],.55))
      tx(x+25,889,names(families)[i],10.2,quiet,TRUE)
    }
    late_years <- sort(analysis$annual$Year[analysis$annual$Series=="Observed"])
    stopifnot(length(late_years)==goat_window_size())
    gaps <- setdiff(seq(obs$First,obs$Last),late_years)
    note <- if(length(gaps)) paste0(" All sources omit the incomplete station seasons ",paste(gaps,collapse=", "),".") else ""
  }
  with_device <- function(open) { open();on.exit(grDevices::dev.off());draw() }
  with_device(function() {
    paper_pdf(out_pdf,width=15.4,height=9.6,onefile=TRUE)
  })
  if(!is.null(out_png))with_device(function()paper_png(out_png,width=2772,height=1728,res=180))
  invisible(out_pdf)
}


# Interactive companion to the station-referenced forty-season comparison.
focus_precip_holdout_viewer <- function(analysis, theory, out_html) {
  score <- analysis$scores
  required <- c("Series","Source","Model","Scenario","First","Last","N","LCV","Lskew","Lkurt",
                "Cov22","Cov23","Cov24","Cov33","Cov34","Cov44","J50","J95","D")
  rows <- score[required]
  stopifnot(!anyNA(rows), !anyDuplicated(rows$Series), all(rows$N == goat_window_size()),
            sum(rows$Series == "Observed") == 1L, sum(rows$Series == "Baseline") == 1L,
            sum(rows$Series == "Weather") == 1L, sum(rows$Source == "GCM") == 2L*length(goat_main_models()))
  annual <- analysis$annual
  years <- lapply(c("Baseline","Observed"), function(id) {
    sort(unique(annual$Year[annual$Series == id]))
  })
  names(years) <- c("early","late")
  stopifnot(length(years$early)==goat_window_size(), length(years$late)==goat_window_size(),
            !length(intersect(years$early,years$late)))
  roles <- ifelse(rows$Source=="GCM","model",tolower(rows$Series))
  styles <- orb_style(roles, rows$Model, rows$Scenario)
  styles$Series <- rows$Series
  colours <- theory_surface_style$colours
  curves <- lapply(names(colours),function(f) {
    z <- unique(theory[theory$Family == f,c("Lskew","Lkurt")])
    z <- z[order(z$Lskew),,drop=FALSE]
    stopifnot(nrow(z)>20L)
    list(name=f,colour=unname(colours[f]),curve=unname(as.matrix(z)))
  })
  payload <- jsonlite::toJSON(list(regions=rows,years=years,styles=styles,surfaceAlpha=theory_surface_style$alpha,
    radii=as.list(setNames(sqrt(stats::qchisq(c(.50,.95),df=3)),c("50","95"))),
    theory=curves),digits=12,auto_unbox=TRUE,na="null")
  html <- r"---(<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>August–September precipitation at Creston | Forty-season historical comparison</title><style>
*{box-sizing:border-box}body{font:15px/1.48 "LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif;color:#182f3a;margin:0;background:#fbfcfc}main{margin:0 auto;max-width:1480px;padding:22px clamp(16px,3vw,48px) 36px}h1{font-size:clamp(24px,3.3vw,38px);line-height:1.15;letter-spacing:-.035em;margin:0 0 7px}p{margin:5px 0;color:#465e67}form{display:flex;flex-wrap:wrap;align-items:end;gap:8px 14px;padding:14px 0;border-block:1px solid #d7e0e2;margin:16px 0 9px}label{font-size:12px;color:#425b66;font-weight:650}select,button{font:14px/1.2 system-ui;color:#182f3a;border:1px solid #b9c8cc;background:white;border-radius:5px;padding:7px 9px}select{display:block;margin-top:3px}button{cursor:pointer;white-space:nowrap}label.check{align-self:center;display:flex;align-items:center;gap:5px}select:disabled{opacity:.55}.panelGrid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,445px),1fr));gap:12px}.panel{background:white;border:1px solid #dce5e6;border-radius:5px;padding:10px 10px 0;min-width:0}.panel h2{margin:0 6px;font-size:17px}.panel p{font-size:13px;margin:1px 6px}.panel canvas{width:100%;display:block;aspect-ratio:1.52;touch-action:none;cursor:grab;outline-offset:-2px}.panel canvas:active{cursor:grabbing}#legend,#families{display:flex;gap:5px 16px;flex-wrap:wrap;margin:5px 0 10px;font-size:12px}.sw{width:11px;height:11px;display:inline-block;border-radius:50%;margin-right:5px;vertical-align:-1px}.diamond{border-radius:1px;transform:rotate(45deg);width:9px;height:9px;margin-right:7px}.square{border-radius:1px}.symbol{white-space:nowrap}#guide{font-size:13px;color:#536871;margin:3px 0 8px}.seasonLedger{margin:8px 0 12px;font-size:13px}summary{cursor:pointer;color:#2a5968;font-weight:600}.numbers{overflow:auto}table{border-collapse:collapse;font-size:13px;white-space:nowrap}th,td{padding:4px 12px;text-align:right;border-bottom:1px solid #e3e9e9;font-variant-numeric:tabular-nums}th:first-child,td:first-child{text-align:left}details p{max-width:100ch;font-variant-numeric:tabular-nums}

.scored{margin:17px 0 5px}.scored h2{font-size:19px;margin:0}.scored p{font-size:13px;margin:2px 0 8px}.scoreGrid{max-width:1020px;width:100%}.scoreGrid .arch{background:#edf3f3;text-align:center}.scoreGrid th:nth-child(2),.scoreGrid td:nth-child(2),.scoreGrid .divider{border-left:1px solid #d9e3e3}.scoreGrid td{padding:5px 10px}.scoreGrid .metric{text-align:right;color:#254552}.pick{font-weight:600;color:#224952;border:0;background:transparent;text-align:left;padding:1px 0;font-size:13px}.pick:hover{text-decoration:underline}.scoreGrid tr.active{background:#eaf1f2}.quiet{color:#7f9195}#readout{font-size:14px;color:#273f45;font-weight:650}.sw.earlyMark{border-radius:1px}.sw.lateMark{width:9px;height:9px;transform:rotate(45deg);border-radius:1px}.sw.sharedMark{border-radius:0 8px}.sw.faint{opacity:.65}#legend{font-size:13px;margin:7px 0 5px}.panelGrid{grid-template-columns:repeat(2,minmax(0,1fr))}.panel canvas{height:auto}#scores tfoot td{white-space:normal}.desc{margin-top:8px;font-size:13px;color:#415e66}#families{margin-top:6px}.panel{overflow:hidden}@media(max-width:780px){.panelGrid{grid-template-columns:1fr}}
#dates{font-size:14px;margin:7px 0} .scoreGrid{width:auto;min-width:min(100%,790px)} .panel h2{font-weight:650} .panel{padding-top:12px} .check input:disabled{opacity:.5} .check:has(input:disabled){color:#849199} .swatch-table{display:inline-block;width:9px;height:9px;margin-right:7px;border-radius:50%} .legendTarget{width:11px;height:11px;transform:rotate(45deg);border-radius:0}.scoreGrid .same{text-align:center;color:#385960} body{background:#f9fbfb}
</style></head><body><main><h1>August–September precipitation at Creston</h1>
<p>How closely do early station observations, PNWNAmet and historical climate simulations reproduce the late observed distribution?</p>
<p id="dates"></p>
<form onsubmit="return false"><label>Compare with late Creston<select id="model"></select></label><label>CMIP6 scenario<select id="scenario"><option value="both">Both scenarios</option><option value="ssp245">SSP2-4.5</option><option value="ssp585">SSP5-8.5</option></select></label><label class="check"><input type="checkbox" id="intersect" checked> Shade shared volume for a selected pair</label><label class="check"><input type="checkbox" id="planes" checked> Theory surfaces</label><button type="button" id="reset">Reset rotation</button></form>
<p id="readout"></p><div id="legend"></div><div id="panels" class="panelGrid"></div><p id="guide">Drag a panel or use the arrow keys to rotate all views together. Each marker gives the centre of its confidence ellipsoid. Fainter arcs show the far side of each ring.</p><div id="families"></div>
<section class="scored"><h2>Agreement with the late observed target</h2><p>Select a bar to isolate a comparison.</p><div id="scores" class="scoreBars"></div></section>
<details class="seasonLedger"><summary>Calendar years used</summary><p id="ledger"></p></details>
<details><summary>Centres of the displayed ellipsoids</summary><div class="numbers"><table><thead><tr><th>Source</th><th>Scenario</th><th>Years</th><th>L-CV</th><th>L-skewness</th><th>L-kurtosis</th></tr></thead><tbody id="numbers"></tbody></table></div></details>
</main><script type="application/json" id="payload">__PAYLOAD__</script><script>
'use strict';
const payload=JSON.parse(document.getElementById('payload').textContent);
const el=id=>document.getElementById(id);
const q95=payload.radii['95'];
const fields=['LCV','Lskew','Lkurt'],axisNames=['L-CV','L-skewness','L-kurtosis'];
const sourceName=id=>({Observed:'Late Creston station',Baseline:'Early Creston station',Weather:'PNWNAmet grid'}[id]||id);
const displayID=r=>r.Source==='GCM'?r.Model:r.Series;
const scenName=id=>({ssp245:'SSP2-4.5',ssp585:'SSP5-8.5'}[id]||'');
const styles=new Map(payload.styles.map(s=>[s.Series,s]));
const styleOf=r=>styles.get(r.Series);
const members=[...new Set(payload.regions.filter(r=>r.Source==='GCM').map(r=>r.Model))].sort();
function exampleStyle(id,scenario){
 const r=payload.regions.find(r=>displayID(r)===id&&(!scenario||r.Scenario===scenario));
 return styleOf(r);
}
const defaultCamera=[1.21,.34];let az=defaultCamera[0],elev=defaultCamera[1];
let scene=[],limits=[],drag=null,raf=0;
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const mul=(A,v)=>A.map(r=>dot(r,v));
const cov=r=>[[r.Cov22,r.Cov23,r.Cov24],[r.Cov23,r.Cov33,r.Cov34],[r.Cov24,r.Cov34,r.Cov44]];
function camera(){
 const a=Math.cos(az),b=Math.sin(az),s=Math.sin(elev),c=Math.cos(elev);
 return [[a,b,0],[b*s,-a*s,c],[-b*c,a*c,s]];
}
function regionLimits(rows){
 const lo=[Infinity,Infinity,Infinity],hi=lo.map(()=>-Infinity);
 for(const r of rows)fields.forEach((k,j)=>{const half=q95*Math.sqrt(r[['Cov22','Cov33','Cov44'][j]]);
 lo[j]=Math.min(lo[j],r[k]-half);hi[j]=Math.max(hi[j],r[k]+half)});
 return lo.map((low,j)=>{let high=hi[j];
 const margin=(high-low)*.05;return [low-margin,high+margin]});
}
function options(elm,choices,selected){
 elm.textContent='';elm.append(...choices.map(([val,name])=>{const x=document.createElement('option');x.value=val;x.textContent=name;return x}));
 elm.value=choices.some(([val])=>val===selected)?selected:choices[0][0];
}
const axesTicks=r=>{
 const target=(r[1]-r[0])/4, ten=Math.pow(10,Math.floor(Math.log10(target)));
 const h=[1,2,2.5,5,10].map(x=>x*ten).find(x=>x>=target);
 const a=[];for(let j=Math.ceil(r[0]/h);j<=Math.floor(r[1]/h);j++)a.push(j*h);
 return a;
};
function rgb(hex){return [1,3,5].map(i=>parseInt(hex.slice(i,i+2),16))}
function swatch(id,colour,kind){return '<span class="symbol"><i class="sw '+kind+'" style="background:'+colour+'"></i>'+id+'</span>'}
function yearText(y){return y[0]+'–'+y[y.length-1]+' · '+y.length+' seasons'}


const memberNumber=id=>members.indexOf(id)+1;
function centrePath(pch,rad){
 const path=new Path2D();
 if(pch===23){path.moveTo(0,-rad);path.lineTo(rad,0);path.lineTo(0,rad);path.lineTo(-rad,0);path.closePath()}
 else if(pch===24){path.moveTo(0,-rad);path.lineTo(rad*.94,rad*.75);path.lineTo(-rad*.94,rad*.75);path.closePath()}
 else if(pch===22)path.rect(-rad*.78,-rad*.78,rad*1.56,rad*1.56);
 else path.arc(0,0,rad,0,2*Math.PI);
 return path;
}
function markerKey(label,style){
 const s=style,fill=s.pch===1?'none':s.marker_bg;
 const shape=s.pch===23?'<polygon points="6,1 11,6 6,11 1,6"/>':
  s.pch===24?'<polygon points="6,1 11,10 1,10"/>':
  s.pch===22?'<rect x="2" y="2" width="8" height="8"/>':
  '<circle cx="6" cy="6" r="'+(s.pch===16?'3':'4')+'"/>';
 return '<span class="symbol"><svg aria-hidden="true" width="12" height="12" viewBox="0 0 12 12" style="vertical-align:-1px;margin-right:5px" fill="'+fill+'" stroke="'+s.marker_col+'" stroke-width="1">'+shape+'</svg>'+label+'</span>';
}
const pct=v=>v>0&&v<.05?'&lt;0.1%':v.toFixed(1)+'%';
function scoreTable(scenarios,selected){
 const ids=['Baseline','Weather',...members];
 const metrics=[['J50','J50 (%)',100],['J95','J95 (%)',100],['D','D',Math.max(1,...payload.regions.map(r=>r.D))]];
 const root=el('scores');root.replaceChildren();
 const ns='http://www.w3.org/2000/svg';
 const add=(parent,tag,attr,txt)=>{const n=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attr))n.setAttribute(k,v);if(txt!==undefined)n.textContent=txt;parent.appendChild(n);return n};
 const W=880,H=56+ids.length*31;
 for(const arch of scenarios){
   const svg=add(root,'svg',{viewBox:`0 0 ${W} ${H}`,role:'img','aria-label':scenName(arch)+' agreement scores',style:'display:block;width:100%;max-width:950px;height:auto;margin:4px 0 12px'});
   add(svg,'text',{x:5,y:16,'font-size':14,'font-weight':600},scenName(arch));
   for(let k=0;k<metrics.length;k++){
     const [key,label,cap]=metrics[k],x=205+k*223;
     add(svg,'text',{x:x+92,y:19,'text-anchor':'middle','font-size':12},label);
     for(const t of [0,cap])add(svg,'text',{x:x+t/cap*180,y:36,'text-anchor':'middle','font-size':10,fill:'#555'},Number(t.toFixed(2)));
   }
   ids.forEach((id,i)=>{
     const r=payload.regions.find(r=>displayID(r)===id&&(r.Source!=='GCM'||r.Scenario===arch));
     const y=50+i*31,group=add(svg,'g',{style:'cursor:pointer',tabindex:0,role:'button','aria-label':sourceName(id)});
     if(id===selected)add(group,'rect',{x:0,y:y-9,width:W,height:28,fill:'#edf0f1'});
     add(group,'text',{x:5,y:y+9,'font-size':12},sourceName(id));
     for(let k=0;k<metrics.length;k++){
       const [key,label,cap]=metrics[k],x=205+k*223,v=r[key],colour=styleOf(r).ink;
       add(group,'line',{x1:x,x2:x+180,y1:y+6,y2:y+6,stroke:'#ddd'});
       if(v>0)add(group,'rect',{x,y:y+1,width:180*v/cap,height:10,fill:colour});
       else add(group,'circle',{cx:x,cy:y+6,r:2,fill:colour});
       add(group,'title',{},label+': '+v.toFixed(3));
     }
     const select=()=>{el('model').value=id;refresh();el('panels').scrollIntoView({block:'start'})};
     group.addEventListener('click',select);group.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();select()}});
   });
 }
}
function refresh(){
 const select=el('model').value, arch=el('scenario').value,scenarios=arch==='both'?['ssp245','ssp585']:[arch];
 const multi=select==='all';
 const modelVisible=multi||members.includes(select);
 const visible=payload.regions.filter(r=>(multi||r.Series==='Observed'||displayID(r)===select)&&(r.Source!=='GCM'||scenarios.includes(r.Scenario)));
 el('intersect').disabled=multi;
 const early=payload.years.early,late=payload.years.late;
 const missing=[];for(let y=late[0];y<=late[late.length-1];y++)if(!late.includes(y))missing.push(y);
 el('ledger').textContent='Early observed baseline ('+early.length+'): '+early.join(', ')+'. Late observed target and every PNWNAmet and GCM comparison ('+late.length+'): '+late.join(', ')+'.';
 el('dates').textContent='Observed baseline '+yearText(early)+'   /   Observed target, PNWNAmet and each model '+yearText(late)+'.'+(missing.length?' Incomplete station seasons excluded from every late series: '+missing.join(', ')+'.':'');
 const keys=[markerKey('Late observed target',exampleStyle('Observed'))];
 if(multi||select==='Baseline')keys.push(markerKey('Early observed baseline',exampleStyle('Baseline')));
 if(multi||select==='Weather')keys.push(markerKey('PNWNAmet',exampleStyle('Weather')));
 if(modelVisible){
   const member=members.includes(select)?select:members[0];
   for(const sc of scenarios){
     let marker=exampleStyle(member,sc);
     if(multi)marker={...marker,marker_bg:'#52646b',marker_col:'#52646b'};
     keys.push(markerKey((multi?'':member+' · ')+scenName(sc),marker));
   }
 }
 if(!multi&&el('intersect').checked)keys.push(swatch('Shared volume','#91619d','sharedMark'));
 el('legend').innerHTML=keys.join('');
 el('families').innerHTML=el('planes').checked?'Theoretical distributions &nbsp; '+payload.theory.map(x=>swatch(x.name,x.colour,'square faint')).join(''):'';
 if(multi){
   el('readout').textContent='All comparisons use the same late observed target. The numbered GCM centres correspond to the table below.';
 }else{
   el('readout').innerHTML=visible.filter(r=>r.Series!=='Observed').map(r=>(r.Source==='GCM'?scenName(r.Scenario)+' · ':'')+sourceName(displayID(r))+' versus late Creston &nbsp; | &nbsp; 50% Jaccard '+pct(r.J50)+' &nbsp; · &nbsp; 95% Jaccard '+pct(r.J95)+' &nbsp; · &nbsp; D '+r.D.toFixed(3)).join('<br>');
 }
 limits=regionLimits(payload.regions);el('panels').textContent='';scene=[];
 for(const sc of (modelVisible?scenarios:['']))for(const level of ['50','95']){
   const rows=visible.filter(r=>r.Source!=='GCM'||r.Scenario===sc);
   const panel=document.createElement('section');panel.className='panel';
   const title=document.createElement('h2');title.textContent=(sc?scenName(sc)+' · ':'')+level+'% joint ellipsoids';
   const desc=document.createElement('p');desc.textContent=multi?'Observed target, early baseline, PNWNAmet and all candidate GCMs':sourceName(select)+' and late Creston';
   const canvas=document.createElement('canvas');canvas.tabIndex=0;canvas.setAttribute('aria-label',title.textContent+' for '+desc.textContent+'. Use arrow keys to rotate.');
   panel.append(title,desc,canvas);el('panels').append(panel);scene.push({canvas,rows,multi,level});interact(canvas);
 }
 scoreTable(scenarios,select);
 el('numbers').innerHTML=visible.map(r=>'<tr><td>'+sourceName(displayID(r))+'</td><td>'+(scenName(r.Scenario)||'—')+'</td><td>'+r.First+'–'+r.Last+'</td>'+fields.map(k=>'<td>'+r[k].toFixed(3)+'</td>').join('')+'</tr>').join('');
 schedule();
}
function schedule(){if(!raf)raf=requestAnimationFrame(()=>{raf=0;for(const view of scene)draw(view)})}
function rotate(dx,dy){az+=dx;elev=Math.max(-1.13,Math.min(1.13,elev+dy));schedule()}
function interact(canvas){
 canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)};
 canvas.onpointermove=e=>{if(!drag)return;rotate((e.clientX-drag[0])*.009,(e.clientY-drag[1])*.008);drag=[e.clientX,e.clientY]};
 canvas.onpointerup=canvas.onpointercancel=()=>{drag=null};
 canvas.onkeydown=e=>{const steps={ArrowLeft:[-.11,0],ArrowRight:[.11,0],ArrowUp:[0,.09],ArrowDown:[0,-.09]};
 if(steps[e.key]){e.preventDefault();rotate(...steps[e.key])}};
}
function draw({canvas,rows,multi,level}){
 const width=Math.max(350,Math.min(920,Math.round(canvas.clientWidth||720)));
 const height=Math.round(width/1.52);canvas.width=width;canvas.height=height;
 const ctx=canvas.getContext('2d',{willReadFrequently:true});if(!ctx)return;
 ctx.fillStyle='white';ctx.fillRect(0,0,width,height);
 const basis=camera(),span=limits.map(x=>x[1]-x[0]),mid=limits.map(x=>(x[0]+x[1])/2);
 const matrix=basis.map(row=>row.map((x,j)=>x/span[j]));
 const fullW=basis[0].reduce((s,v)=>s+Math.abs(v),0),fullH=basis[1].reduce((s,v)=>s+Math.abs(v),0);
 const fit=Math.min((width-112)/fullW,(height-75)/fullH),cx=width/2,cy=(height-7)/2;
 const q=v=>mul(matrix,v.map((x,j)=>x-mid[j]));
 const screen=qv=>[cx+fit*qv[0],cy-fit*qv[1]];
 const project=v=>screen(q(v));
 function line(a,b,colour,w){ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);ctx.strokeStyle=colour;ctx.lineWidth=w;ctx.stroke()}
 function tx(s,x,y,size,col,align='center',bold=false){ctx.font=(bold?'600 ':'')+size+'px "LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif';ctx.fillStyle=col;ctx.textAlign=align;ctx.fillText(s,x,y)}
 function corner(bits){return limits.map((x,j)=>x[bits[j]])}
 const points=[],edges=[];
 for(let i=0;i<8;i++){const b=[i&1,(i>>1)&1,(i>>2)&1];points[i]=corner(b);
   for(let j=0;j<3;j++)if(b[j]===0)edges.push([i,i+(1<<j),j]);
 }
 for(const [a,b] of edges)line(project(points[a]),project(points[b]),'#dce5e6',.85);
 const ground=[limits[0][0],limits[1][0],limits[2][0]];
 for(let j=0;j<2;j++)for(const v of axesTicks(limits[j])){
   const u=ground.slice();u[j]=v;const t=u.slice();t[1-j]=limits[1-j][1];line(project(u),project(t),'#edf1f2',.7);
 }
 function axis(i){
   let candidates=edges.filter(edge=>edge[2]===i);
   let best=candidates[0],maxScore=-Infinity;
   for(const e of candidates){const a=project(points[e[0]]),b=project(points[e[1]]);
     const dx=(a[0]+b[0])/2-cx,dy=(a[1]+b[1])/2-cy;
     const score=i===2?-dx*1.5+dy*.12:dy+(i===0?1:-1)*dx*.25;
     if(score>maxScore){maxScore=score;best=e}
   }
   const endpoint=points[best[0]].slice(),aa=project(endpoint),bb=project(points[best[1]]);
   const mx=(aa[0]+bb[0])/2,my=(aa[1]+bb[1])/2,dx=bb[0]-aa[0],dy=bb[1]-aa[1];
   let nx=-dy,ny=dx,n=Math.hypot(nx,ny);nx/=n;ny/=n;
   if(nx*(mx-cx)+ny*(my-cy)<0){nx=-nx;ny=-ny}
   line(aa,bb,'#84979e',1.05);
   for(const v of axesTicks(limits[i])){const p=endpoint.slice();p[i]=v;const pos=project(p);
     const abs=Math.abs(v)<1e-10?0:v;const precision=span[i]<.12?3:2;
     tx(abs.toFixed(precision),pos[0]+nx*14,pos[1]+ny*14+3,10,'#52646b')}
   ctx.save();ctx.translate(mx+nx*30,my+ny*30);let angle=Math.atan2(dy,dx);
   if(angle>Math.PI/2)angle-=Math.PI;if(angle< -Math.PI/2)angle+=Math.PI;ctx.rotate(angle);
   tx(axisNames[i],0,3,11,'#294651','center',true);ctx.restore();
 }
 if(el('planes').checked){
   // Family loci extend across L-CV. Clip the polygons to the displayed skew and kurtosis range.
   function clip(poly,k,bound,above){let result=[];if(!poly.length)return result;
     let a=poly[poly.length-1],inA=above?a[k]>=bound:a[k]<=bound;
     for(const b of poly){const inB=above?b[k]>=bound:b[k]<=bound;
      if(inA!==inB){const f=(bound-a[k])/(b[k]-a[k]);result.push(a.map((v,j)=>v+(b[j]-v)*f))}
      if(inB)result.push(b);a=b;inA=inB}return result}
   for(const f of payload.theory){
     const xy=f.curve,co=rgb(f.colour);ctx.fillStyle='rgba('+co.join(',')+','+payload.surfaceAlpha+')';
     // Batch the strips into one fill to avoid repeatedly painting chart seams.
     ctx.beginPath();
     for(let i=1;i<xy.length;i++){
       if(xy[i][0]<limits[1][0]||xy[i-1][0]>limits[1][1])continue;
       let poly=[[limits[0][0],...xy[i-1]],[limits[0][1],...xy[i-1]],[limits[0][1],...xy[i]],[limits[0][0],...xy[i]]];
       for(let k=1;k<=2;k++){poly=clip(poly,k,limits[k][0],true);poly=clip(poly,k,limits[k][1],false)}
       poly.forEach((p,j)=>{const s=project(p);if(j===0)ctx.moveTo(...s);else ctx.lineTo(...s)});if(poly.length)ctx.closePath();
     }
     ctx.fill();
   }
 }
 const buffer=ctx.getImageData(0,0,width,height),pix=buffer.data,hits=new Array(width*height);
 const radius=payload.radii[level],rims=[];
 const unit=v=>{const n=Math.hypot(...v);return v.map(x=>x/n)};
 const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
 const light=unit([-.56,.68,.47]),halfLight=unit([light[0],light[1],light[2]+1]);
 for(const r of rows){
   const cc=cov(r),c=q(fields.map(k=>r[k])),sc=screen(c),projected=matrix.map(row=>matrix.map(w=>dot(row,mul(cc,w))*radius*radius));
   const [[xx,xy,xz],[,yy,yz],[,,zz]]=projected,det=xx*yy-xy*xy;
   if(det<=0)continue;
   const ax=(xz*yy-yz*xy)/det,ay=(yz*xx-xz*xy)/det;
   const thick=Math.sqrt(Math.max(0,zz-ax*xz-ay*yz));
   const style=styleOf(r), pigment=rgb(style.fill);
   const measured=style.role==='observed', reference=style.role!=='model';
   const rx=fit*Math.sqrt(xx),ry=fit*Math.sqrt(yy);
   const diagDiff=Math.hypot(xx-yy,2*xy),lambda=(xx+yy+diagDiff)/2;
   // The shared figure shader combines a physical surface normal with a softer
   // unit-sphere light, keeping curvature visible for thin, tilted regions.
   const L00=Math.sqrt(cc[0][0]),L10=cc[1][0]/L00,L20=cc[2][0]/L00;
   const L11=Math.sqrt(cc[1][1]-L10*L10),L21=(cc[2][1]-L20*L10)/L11;
   const L22=Math.sqrt(cc[2][2]-L20*L20-L21*L21);
   const M=matrix.map(m=>[m[0]*L00+m[1]*L10+m[2]*L20,m[1]*L11+m[2]*L21,m[2]*L22]);
   const right=unit(M[0]),up=unit(M[1].map((v,j)=>v-dot(M[1],right)*right[j]));
   let toward=unit(cross(M[0],M[1]));
   if(dot(toward,M[2])<0)toward=toward.map(x=>-x);
   rims.push({style,sc,M,toward,rx:fit*Math.sqrt(lambda),ry:fit*Math.sqrt(det/lambda),
              rotation:.5*Math.atan2(-2*xy,xx-yy)});
   const soft=unit(right.map((v,j)=>-.48*v+.55*up[j]+.69*toward[j]));
   function sphereLight(d){
     // Express a unit-sphere dot product in camera coordinates once per shell.
     const w2=d[2]/L22,w1=(d[1]-L21*w2)/L11,w0=(d[0]-L10*w1-L20*w2)/L00;
     return mul(basis,[w0,w1,w2].map((w,j)=>w*span[j]/radius));
   }
   const softCam=sphereLight(soft),softHalfCam=sphereLight(unit(soft.map((v,j)=>v+toward[j])));
   for(let sy=Math.max(0,Math.floor(sc[1]-ry));sy<=Math.min(height-1,Math.ceil(sc[1]+ry));sy++){
     const y=(sc[1]-sy-.5)/fit;
     for(let sx=Math.max(0,Math.floor(sc[0]-rx));sx<=Math.min(width-1,Math.ceil(sc[0]+rx));sx++){
       const x=(sx+.5-sc[0])/fit,u=(yy*x-xy*y)/det,v=(xx*y-xy*x)/det;
       const h=1-x*u-y*v;if(h<=0)continue;
       const z=Math.sqrt(h),nx=thick*u/z-ax,ny=thick*v/z-ay,n=Math.hypot(nx,ny,1);
       const front=ax*x+ay*y+thick*z,back=ax*x+ay*y-thick*z;
       const lit=Math.max(0,(nx*light[0]+ny*light[1]+light[2])/n);
       const softLit=Math.max(0,x*softCam[0]+y*softCam[1]+front*softCam[2]);
       const illumination=.42*lit+.58*softLit;
       const shine=.26*Math.max(0,(nx*halfLight[0]+ny*halfLight[1]+halfLight[2])/n)**20+
                   .74*Math.max(0,x*softHalfCam[0]+y*softHalfCam[1]+front*softHalfCam[2])**13;
       const edge=.65*(1-1/n)**2+.35*(1-z)**2,reflected=Math.min(.93,.04+.15*illumination+.67*shine);
       const opacity=measured?.65+.24*z+.06*edge:reference?.10+.22*z+.13*edge+.20*shine:
                     .025+.076*z+.105*edge+.27*shine+.080*Math.max(0,1-illumination)**1.5;
       const colour=pigment.map(c=>(1-reflected)*c*(.23+.74*illumination)+255*reflected);
       const index=sy*width+sx;
       if(!hits[index])hits[index]=[];
       hits[index].push([c[2]+front,opacity,...colour,c[2]+back]);
     }
   }
 }
 for(let i=0;i<hits.length;i++)if(hits[i]){
   const p=i*4,list=hits[i];
   if(!multi && el('intersect').checked && list.length===2){
     const top=Math.min(list[0][0],list[1][0]),bottom=Math.max(list[0][5],list[1][5]);
     // Overlapping depth intervals correspond to a genuine common 3D volume along this ray.
     if(top>bottom)list.push([top+1e-9,.62,145,97,157,bottom]);
   }
   list.sort((a,b)=>a[0]-b[0]);
   for(const h of hits[i])for(let j=0;j<3;j++)pix[p+j]=pix[p+j]*(1-h[1])+h[j+2]*h[1];
 }
 ctx.putImageData(buffer,0,0);
 const rank={model:0,baseline:1,weather:2,transfer:3,observed:4};
 rims.sort((a,b)=>rank[a.style.role]-rank[b.style.role]);
 // M maps unit-sphere coordinates through the covariance factor into camera space.
 // In those coordinates dot(u,toward) has the sign of the surface normal toward
 // the camera. Its exact zeros split each closed ring into front and back halves.
 const ringPairs=[[0,1],[0,2],[1,2]],halfSteps=48;
 const ringScale=fit*radius;
 for(const front of [false,true]){
   for(const {style,sc,M,toward} of rims){
     const alpha=front?style.ring_front_alpha:style.ring_back_alpha;
     ctx.strokeStyle='rgba('+rgb(style.ring_ink).join(',')+','+alpha+')';
     ctx.lineWidth=style.ring_lwd;
     for(const [a,b] of ringPairs){
       const phase=Math.atan2(toward[b],toward[a]);
       const start=phase+(front?-Math.PI/2:Math.PI/2);
       ctx.beginPath();
       for(let step=0;step<=halfSteps;step++){
         const angle=start+Math.PI*step/halfSteps,ca=Math.cos(angle),sa=Math.sin(angle);
         const x=sc[0]+ringScale*(M[0][a]*ca+M[0][b]*sa);
         const y=sc[1]-ringScale*(M[1][a]*ca+M[1][b]*sa);
         if(step===0)ctx.moveTo(x,y);else ctx.lineTo(x,y);
       }
       ctx.stroke();
     }
   }
 }
 for(const {style,sc,rx,ry,rotation} of rims){
   ctx.beginPath();ctx.ellipse(sc[0],sc[1],rx,ry,rotation,0,2*Math.PI);
   ctx.strokeStyle='rgba('+rgb(style.ink).join(',')+','+style.rim_alpha+')';ctx.lineWidth=style.rim_lwd;ctx.stroke();
 }
 const ordered=[...rows].sort((a,b)=>rank[styleOf(a).role]-rank[styleOf(b).role]);
 for(const r of ordered){
   const [x,y]=project(fields.map(k=>r[k])),id=displayID(r),style=styleOf(r);
   const rad=style.marker_cex*4.8,path=centrePath(style.pch,rad);
   ctx.save();ctx.translate(x,y);
   if(style.pch!==1){ctx.fillStyle=style.marker_bg;ctx.fill(path)}
   if(style.pch!==16){ctx.strokeStyle=style.marker_col;ctx.lineWidth=style.marker_lwd;ctx.stroke(path)}
   ctx.restore();
   if(multi&&r.Source==='GCM')tx(String(memberNumber(id)),x+rad+1,y-rad,9,style.ink,'left',true);
 }
 [0,1,2].forEach(axis);
}
options(el('model'),[['all','All sources'],['Baseline','Early Creston station'],['Weather','PNWNAmet'],...members.map(m=>[m,m])],'all');
for(const key of ['scenario','model','intersect','planes'])el(key).onchange=()=>refresh();
el('reset').onclick=()=>{[az,elev]=defaultCamera;schedule()};
window.addEventListener('resize',schedule);refresh();
</script></body></html>)---"
  dir.create(dirname(out_html),recursive=TRUE,showWarnings=FALSE)
  # Fixed split avoids treating JSON backslashes as replacement patterns.
  pieces <- strsplit(html,"__PAYLOAD__",fixed=TRUE)[[1L]]
  writeLines(enc2utf8(paste0(pieces[1L],payload,pieces[2L])),out_html,useBytes=TRUE)
  invisible(out_html)
}


# ============================================================================
# Training-only climate predictor screen and transfer figures
# ============================================================================
focus_screen_catalog <- function(input_root) {
  daily <- utils::read.csv(file.path(input_root, "Fresh_Observations/Creston/daily/1142160.csv.gz"),
                           colClasses = c(Date = "character"))
  if (!all(as.character(daily$ClimateID) == "1142160")) stop("Unexpected station identifier.")
  flow <- anchor_september(input_root,"08NH004")
  annual <- data.frame(Year=flow$Year,Goat=flow$Min5)
  focus_screen_build(daily, annual)
}

# Historical screen: four predictor families using the same daily input
# variables as CanDCS-M6. Convert Tmin and Tmax to Kelvin and calculate
# daily mean temperature as (Tmin + Tmax)/2. Sum precipitation and average
# daily temperatures over each consecutive-month interval.
goat_predictor_spec <- function() data.frame(
  Family=c("P","Tmin","Tmax","T"),
  Label=c("total precipitation","mean minimum temperature",
          "mean maximum temperature","mean temperature"),
  PlotLabel=c("Precipitation","Mean minimum temperature (K)",
              "Mean maximum temperature (K)","Mean temperature (K)"),
  Column=c("Precip_mm","Tmin_C","Tmax_C","(Tmin_C + Tmax_C)/2"),
  Aggregation=c("sum","mean","mean","mean"),
  Unit=c("mm",rep("K",3L)),stringsAsFactors=FALSE)

goat_predictor_count <- function() 78L*nrow(goat_predictor_spec())
goat_predictor_file <- function(kind) {
  suffix <- switch(kind,scores="candidate_scores.csv",draws="bootstrap_draws.rds",stop("Unknown predictor output kind."))
  paste("Common_record",goat_predictor_count(),suffix,sep="_")
}
GOAT_PREDICTOR_SCREEN_ID <- "REGULARIZED PREDICTOR SCREEN — COMMON YEARS, KELVIN, ADMISSIBLE BOOTSTRAP TRIPLETS, 2000 RESAMPLES (r34)"

focus_screen_build <- function(daily,annual) {
  months <- c(10:12, 1:9)
  spec <- goat_predictor_spec()
  climate_columns <- c(P = "Precip_mm", Tmin = "Tmin_C", Tmax = "Tmax_C")
  stopifnot(all(c("Date",unname(climate_columns))%in%names(daily)),
            all(vapply(daily[unname(climate_columns)],is.numeric,logical(1L))),
            !anyDuplicated(daily$Date), !is.unsorted(daily$Date),
            !is.unsorted(annual$Year, strictly = TRUE))
  # Weather records must include every day of a selected calendar month.
  dates <- as.Date(daily$Date)
  monthly_key <- format(dates, "%Y-%m")
  group <- match(monthly_key, unique(monthly_key))
  first <- as.Date(paste0(unique(monthly_key), "-01"))
  next_first <- as.Date(format(first + 32L, "%Y-%m-01"))
  required <- as.integer(next_first - first)
  x <- as.matrix(daily[unname(climate_columns)])
  colnames(x) <- names(climate_columns)
  # Use the same temperature inputs as the CMIP6 archive (tasmin and tasmax).
  # Preserve missing observations: daily mean temperature requires both Tmin and Tmax.
  # Kelvin conversion is applied once, before aggregation and L-moments.
  x[,c("Tmin","Tmax")] <- x[,c("Tmin","Tmax"),drop=FALSE]+273.15
  stopifnot(!anyNA(dates),!any(is.finite(x[,"P"]) & x[,"P"]<0),
    !any(is.finite(x[,c("Tmin","Tmax")]) & x[,c("Tmin","Tmax")]<=0),
    !any(is.finite(x[,"Tmin"]) & is.finite(x[,"Tmax"]) & x[,"Tmin"]>x[,"Tmax"]))
  x <- cbind(x,T=(x[,"Tmin"]+x[,"Tmax"])/2)
  finite <- is.finite(x)
  observed <- rowsum(finite * 1L, group, reorder = FALSE)
  summed <- rowsum(replace(x, !finite, 0), group, reorder = FALSE)
  summed[observed != required] <- NA_real_
  ix <- vapply(months, function(m) {
    match(sprintf("%04d-%02d", annual$Year - as.integer(m >= 10L), m), unique(monthly_key))
  }, integer(nrow(annual)))
  as_month_matrix <- function(z) {
    matrix(z[ix], nrow = nrow(annual), dimnames = list(annual$Year, month.abb[months]))
  }
  daily_counts <- as_month_matrix(required)
  monthly <- lapply(colnames(x), function(id) as_month_matrix(summed[, id]))
  names(monthly) <- colnames(x)
  # All climate variables and windows compete on identical September flow years.
  common <- Reduce(`&`, lapply(monthly, function(z) rowSums(!is.finite(z)) == 0L))
  common <- common & is.finite(annual$Goat)
  yr <- annual$Year[common]
  if (length(yr) < 10L) stop("Too few complete Goat and Creston water years for chronological halves.")
  windows <- do.call(rbind, lapply(seq_along(months), function(start) {
    data.frame(StartWY = start, EndWY = seq.int(start, length(months)))
  }))
  families <- spec$Family
  pools <- expand.grid(Window = seq_len(nrow(windows)), Family = families, stringsAsFactors = FALSE)
  meta <- data.frame(Family = pools$Family, windows[pools$Window, ], row.names = NULL)
  meta$Duration <- meta$EndWY - meta$StartWY + 1L
  meta$EndsSeptember <- meta$EndWY == length(months)
  meta$StartMonth <- months[meta$StartWY]
  meta$EndMonth <- months[meta$EndWY]
  meta$Predictor <- sprintf("%s_%02d_%02d", meta$Family, meta$StartMonth, meta$EndMonth)
  mon_label <- month.abb[meta$StartMonth]
  multi <- meta$Duration > 1L
  mon_label[multi] <- paste0(mon_label[multi], "–", month.abb[meta$EndMonth[multi]])
  ii <- match(meta$Family,spec$Family)
  meta$Label <- paste(mon_label,spec$Label[ii])
  meta$Unit <- spec$Unit[ii]
  meta$Aggregation <- spec$Aggregation[ii]
  meta$SourceField <- spec$Column[ii]
  # A mask supports month filters in the viewer. Only contiguous masks are built.
  bits <- bitwShiftL(1L, seq_along(months) - 1L)
  meta$Months <- vapply(seq_len(nrow(meta)), function(i) {
    paste(month.abb[months[meta$StartWY[i]:meta$EndWY[i]]], collapse = ",")
  }, character(1))
  meta$MonthMask <- vapply(seq_len(nrow(meta)), function(i) sum(bits[meta$StartWY[i]:meta$EndWY[i]]), integer(1))
  meta$Contiguous <- TRUE
  selected <- vapply(seq_len(nrow(meta)), function(i) {
    mons <- seq.int(meta$StartWY[i], meta$EndWY[i])
    fam <- meta$Family[i]
    z <- monthly[[fam]][common, mons, drop=FALSE]
    aggregation <- meta$Aggregation[i]
    total <- rowSums(z)
    if(aggregation=="sum") return(total)
    if(aggregation!="mean") stop("Unknown predictor aggregation: ",aggregation)
    total / rowSums(daily_counts[common, mons, drop=FALSE])
  }, numeric(length(yr)))
  dimnames(selected) <- list(as.character(yr), meta$Predictor)
  meta <- meta[c("Predictor", "Label", "Family", "Unit", "Aggregation", "SourceField", "MonthMask", "Months", "StartWY","EndWY",
                 "StartMonth", "EndMonth", "Duration", "Contiguous", "EndsSeptember")]
  annual <- annual[common, , drop = FALSE]
  n <- nrow(annual)
  half <- ceiling(n/2L)
  splits <- data.frame(Year=annual$Year,
    Block=rep(c("Training","Test"),c(half,n-half)))
  stopifnot(identical(rownames(selected),as.character(splits$Year)),
    identical(splits$Year,annual$Year),max(splits$Year[splits$Block=="Training"])<min(splits$Year[splits$Block=="Test"]))
  stopifnot(nrow(meta)==goat_predictor_count(),sum(meta$EndsSeptember)==12L*nrow(spec),
    all(table(meta$Family)==78L),!anyDuplicated(meta$Predictor),all(is.finite(selected)),
    all(selected[,meta$Unit=="K",drop=FALSE]>0),all(selected[,meta$Unit=="mm",drop=FALSE]>=0))
  list(X = selected, meta = meta, annual = annual, splits = splits)
}

# Synthetic test using precipitation and daily minimum and maximum temperatures.
# Check derived daily mean temperature, Kelvin conversion, leap-day weighting,
# common-year completeness, and all candidate identities.
goat_predictor_self_test <- function() {
  years <- 2000:2017
  dates <- seq.Date(as.Date("1999-10-01"),as.Date("2017-09-30"),by="day")
  d <- data.frame(Date=as.character(dates),Precip_mm=1+seq_along(dates)%%5,
    Tmin_C=-15+20*sin(seq_along(dates)/45),Tmax_C=5+20*sin(seq_along(dates)/45))
  # A missing minimum or maximum invalidates the corresponding common water year.
  d$Tmax_C[d$Date=="2002-02-15"] <- NA_real_
  d$Tmin_C[d$Date=="2003-11-17"] <- NA_real_
  dat <- focus_screen_build(d,data.frame(Year=years,Goat=seq_along(years)+1))
  stopifnot(identical(dat$annual$Year,years[!years%in%c(2002L,2004L)]),
    ncol(dat$X)==312L,nrow(dat$X)==16L,all(dat$X[,dat$meta$Unit=="K"]>0),
    identical(dat$splits$Year,dat$annual$Year),
    all(as.integer(table(factor(dat$splits$Block,levels=c("Training","Test"))))==c(8L,8L)))
  for(y in dat$annual$Year) {
    ix <- d$Date>=sprintf("%d-10-01",y-1L) & d$Date<=sprintf("%d-09-30",y)
    for(j in seq_len(nrow(dat$meta))) {
      m <- dat$meta[j,]; months <- c(10:12,1:9)[m$StartWY:m$EndWY]
      keep <- ix & as.integer(substr(d$Date,6L,7L))%in%months
      v <- if(m$Family=="T") (d$Tmin_C[keep]+d$Tmax_C[keep])/2 else d[[m$SourceField]][keep]
      if(m$Unit=="K")v<-v+273.15
      want <- switch(m$Aggregation,sum=sum(v),mean=mean(v))
      got <- dat$X[as.character(y),m$Predictor]
      stopifnot(isTRUE(all.equal(unname(got),want,tolerance=1e-12)))
    }
  }
  # Translation changes L-CV, but not L-skewness or L-kurtosis. Use the shared
  # L-moment implementation to check the actual ratio identities.
  temperature <- dat$X[,"Tmin_01_02"]
  a <- goat_tau_lmom(matrix(temperature,nrow=1L))
  b <- goat_tau_lmom(matrix(temperature-273.15,nrow=1L))
  stopifnot(abs(a$L[1,1]-b$L[1,1]-273.15)<1e-10,
    max(abs(a$L[1,2:4]-b$L[1,2:4]))<1e-10,
    max(abs(a$tau[1,2:3]-b$tau[1,2:3]))<1e-10,
    a$tau[1,1]>0,abs(a$tau[1,1]-b$tau[1,1])>1e-8)
  stopifnot(max(abs(dat$X[,"T_10_09"]-(dat$X[,"Tmin_10_09"]+dat$X[,"Tmax_10_09"])/2))<1e-10)
  message("Predictor self-test passed: 312 candidates, daily mean from Tmin/Tmax, Kelvin conversion, daily weighting, and common-year completeness.")
  invisible(TRUE)
}

focus_screen_rank <- function(s) {
  for (metric in c("Jaccard50","Jaccard95","DistanceToObserved")) {
    value <- if(metric=="DistanceToObserved") s[[metric]] else -s[[metric]]
    suffix <- switch(metric,Jaccard50="J50",Jaccard95="J95",DistanceToObserved="Distance")
    ok <- s$Predictor!="GOAT_STATIONARY" & focus_screen_eligible(s)
    r <- rep(NA_integer_,nrow(s))
    r[ok] <- as.integer(rank(value[ok],ties.method="min"))
    s[[paste0("Rank",suffix,"Admissible")]] <- r
  }
  s
}

focus_screen_eligible <- function(scores) with(scores,
  BasicBounds %in% TRUE & is.finite(Jaccard50) & is.finite(Jaccard95) & is.finite(DistanceToObserved))

focus_screen_winner <- function(scores) {
  d <- scores[focus_screen_eligible(scores),,drop=FALSE]
  if(!nrow(d))stop("No theoretically admissible predictor with finite scores on the common record.")
  d[order(-d$Jaccard50,-d$Jaccard95,d$DistanceToObserved,d$Predictor,method="radix")[1L],,drop=FALSE]
}

focus_screen_require_precip <- function(winner) {
  if(nrow(winner)!=1L || !identical(as.character(winner$Predictor),"P_08_09"))
    stop("Common-record Jaccard selection favours ",paste(winner$Label,collapse=", "),
         ". Review the precipitation-specific production model before calibration; no automatic switch.",call.=FALSE)
  message("Selected predictor on identical common years: ",winner$Label,
          ". Full paired record is reserved for subsequent calibration.")
  invisible(TRUE)
}

# Verify that Figure 02d(b) is an exact view of the same comparison as 02d(a).
focus_screen_assert_comparison <- function(screen,paired) {
  d <- screen$scores; w <- focus_screen_winner(d)
  focus_screen_require_precip(w)
  stopifnot(nrow(d)==goat_predictor_count(),!anyDuplicated(d$Predictor),
    setequal(d$Predictor,screen$meta$Predictor),all(d$CoefficientTestDischargeUsed%in%FALSE),
    identical(as.integer(paired$splits$Year),as.integer(screen$splits$Year)),
    identical(as.character(paired$splits$Block),as.character(screen$splits$Block)),
    identical(as.character(paired$held$PredictorID),c("GOAT_OBS","P_08_09","GOAT_STATIONARY")))
  tr <- screen$splits$Year[screen$splits$Block=="Training"]
  te <- screen$splits$Year[screen$splits$Block=="Test"]
  stopifnot(!anyDuplicated(c(tr,te)),max(tr)<min(te),
    all(d$FitN==length(tr)),all(d$EvaluateN==length(te)),
    all(d$FitStartYear==min(tr)),all(d$FitEndYear==max(tr)),
    all(d$StartYear==min(te)),all(d$EndYear==max(te)),
    all(paired$held$NTarget==length(te)),all(paired$held$NTrain[2:3]==length(tr)))
  same <- function(x,y)isTRUE(all.equal(as.numeric(unlist(x)),as.numeric(unlist(y)),tolerance=1e-10))
  cov <- c("Cov22","Cov23","Cov24","Cov33","Cov34","Cov44")
  p <- paired$held[2L,,drop=FALSE]; b <- paired$held[3L,,drop=FALSE]; o <- paired$held[1L,,drop=FALSE]
  stopifnot(same(p[c("Jaccard50","Jaccard95","Distance")],w[c("Jaccard50","Jaccard95","DistanceToObserved")]),
    same(p[c("Pred2","Pred3","Pred4",cov)],w[c("Pred_tau2","Pred_tau3","Pred_tau4",cov)]),
    same(o[c("Pred2","Pred3","Pred4")],w[c("Obs_tau2","Obs_tau3","Obs_tau4")]),
    same(b[c("Jaccard50","Jaccard95","Distance")],screen$stationary[c("Jaccard50","Jaccard95","DistanceToObserved")]))
  invisible(TRUE)
}

# Verify that the subsequent selected-predictor calibration uses the full paired
# record and does not change the observed precipitation or flow on common years.
focus_screen_assert_full_record <- function(screen,full,screen_dir) {
  common <- utils::read.csv(file.path(screen_dir,"Common_annual_predictor_inputs.csv"))
  i <- match(common$Year,full$Year)
  stopifnot(identical(as.integer(common$Year),as.integer(screen$splits$Year)),
    !anyNA(i),nrow(full)>=nrow(common),
    isTRUE(all.equal(common$Goat,full$Goat[i],tolerance=1e-10)),
    isTRUE(all.equal(common$P_08_09,full$P_08_09[i],tolerance=1e-10)))
  invisible(TRUE)
}

# Fair comparison: every predictor uses the same complete-record split and
# bootstrap-year banks. The test discharge is used only in scoring.
focus_predictor_screen_data <- function(input_root, out_dir, settings) {
  dat <- focus_screen_catalog(input_root)
  annual <- dat$annual; splits <- dat$splits; meta <- dat$meta
  B <- as.integer(settings$B);seed <- as.integer(settings$seed);lambda <- 1
  if(!is.null(settings$lambda))stopifnot(settings$lambda==lambda)
  directions <- historical$ms_hist_regional_directions()
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  write_table <- function(x,name)utils::write.csv(x,file.path(out_dir,paste0(name,".csv")),row.names=FALSE,na="")
  train <- which(splits$Block=="Training"); target <- which(splits$Block=="Test")
  stage <- "Common record"
  stopifnot(identical(c(train,target),seq_len(nrow(annual))))
  bank <- goat_test_bank(annual$Goat[train],annual$Goat[target],B,seed)
  baseline <- goat_test_geometry(bank$q0[1L,],bank$stationary_cov,bank,directions)
  rows <- draws <- vector("list",nrow(meta));names(draws) <- meta$Predictor
  chosen_transfer <- chosen_geometry <- NULL
  for(j in seq_len(nrow(meta))) {
    id <- meta$Predictor[j]
    a <- goat_test_transfer(dat$X[train,j],dat$X[target,j],bank$q0,bank$train,bank$test,lambda)
    pred <- a$predicted[1L,]; beta <- a$beta[1L,]; p0 <- a$p0[1L,]
    # Inadmissible point estimates remain identifiable in the audit/heatmap,
    # but receive no comparison scores and cannot enter the ranking.
    g <- goat_test_geometry(if(a$admissible[1L])pred else rep(NA_real_,3L),
      a$covariance,bank,directions)
    if(id=="P_08_09") {chosen_transfer <- a; chosen_geometry <- g}
    cov_ok <- !is.null(historical$ms_ratio_region(pred,a$covariance))
    finite <- a$finite[-1L]; admiss <- a$admissible[-1L]
    issue <- a$issue[1L]
    d <- data.frame(Predictor=id,FitN=length(train),EvaluateN=length(target),
      FitFiniteN=length(train),EvalFiniteN=length(target),
      FitStartYear=min(annual$Year[train]),FitEndYear=max(annual$Year[train]),
      FitPredictor_tau2=p0[1],FitPredictor_tau3=p0[2],FitPredictor_tau4=p0[3],
      Rho2=beta[1],Rho3=beta[2],Rho4=beta[3],
      Pred_tau2=pred[1],Pred_tau3=pred[2],Pred_tau4=pred[3],
      Obs_tau2=bank$q1[1,1],Obs_tau3=bank$q1[1,2],Obs_tau4=bank$q1[1,3],
      BasicBounds=!nzchar(issue),Jaccard50=g$jaccard[1],Jaccard95=g$jaccard[2],DistanceToObserved=g$distance,
      goat_test_cov_fields(a$covariance),goat_test_cov_fields(a$coefficient_covariance,"BetaCov"),
      FitPredictorLMRatioIssue=lm_ratio_issue(p0),
      EvalPredictorLMRatioIssue=lm_ratio_issue(a$p1[1L,]),
      LMRatioIssue=issue,Reason=if(nzchar(issue))issue else if(!cov_ok)"Undefined score or singular covariance"else "",
      BootstrapDraws=B,FiniteBootstrapDraws=sum(finite),AdmissibleBootstrapDraws=sum(admiss),
      RejectedBootstrapDraws=B-sum(admiss),CovarianceDraws=sum(admiss),
      FiniteBootstrapPercent=100*mean(finite),AdmissibleBootstrapPercent=100*mean(admiss),
      CoefficientTestDischargeUsed=FALSE,TransferMethod="Training-only regularized anchored difference",Lambda=lambda,AngularDirections=nrow(directions),
      Stage=stage,StartYear=min(annual$Year[target]),EndYear=max(annual$Year[target]),row.names=NULL)
    for(r in 1:3) {
      k <- r+1L; b <- a$beta[-1L,r];v <- a$variance[1L,r]
      good <- admiss & is.finite(b)
      ci <- if(any(good))stats::quantile(b[good],c(.025,.975),names=FALSE)else rep(NA_real_,2L)
      d[[paste0("PrecipOrTemperaturePenaltyVariance",k)]] <- v
      d[[paste0("UncertainDenominator",k)]] <- abs(p0[r])<=stats::qnorm(.975)*sqrt(v)
      d[[paste0("BetaLower95_",k)]] <- ci[1L]; d[[paste0("BetaUpper95_",k)]] <- ci[2L]
    }
    rows[[j]] <- d
    draws[[j]] <- list(beta=a$beta,predicted=a$predicted,finite=a$finite,admissible=a$admissible)
    if(j%%26L==0L||j==nrow(meta))message("Regularized predictor screen (",stage,"): ",j,"/",nrow(meta),
      " predictors, ",B," paired bootstrap draws each.")
  }
  z <- do.call(rbind,rows)
  vals <- as.list(as.data.frame(dat$X[c(train,target),,drop=FALSE]))
  z$StageAliasID <- meta$Predictor[match(vals,vals)]
  z <- focus_screen_rank(z)
  reference <- data.frame(Stage=stage,Jaccard50=baseline$jaccard[1],Jaccard95=baseline$jaccard[2],
    DistanceToObserved=baseline$distance,FitN=length(train),EvaluateN=length(target),
    FitStartYear=min(annual$Year[train]),FitEndYear=max(annual$Year[train]),
    StartYear=min(annual$Year[target]),EndYear=max(annual$Year[target]))
  saveRDS(list(train_years=annual$Year[train],test_years=annual$Year[target],
    bank=bank,draws=draws,lambda=lambda,seed=seed,screen_id=GOAT_PREDICTOR_SCREEN_ID,
    ratio_covariance_policy=GOAT_RATIO_COVARIANCE_POLICY),
    file.path(out_dir,goat_predictor_file("draws")),compress="gzip")
  scores <- cbind(z,meta[setdiff(names(meta),"Predictor")],row.names=NULL)
  stationary <- reference
  winner <- focus_screen_winner(scores)
  for(metric in c("Jaccard50","Jaccard95","DistanceToObserved")) {
    eligible <- scores[focus_screen_eligible(scores),,drop=FALSE]
    best <- if(metric=="DistanceToObserved")which.min(eligible[[metric]])else which.max(eligible[[metric]])
    message("Common-record screen best by ",metric,": ",eligible$Label[best]," (",format(eligible[[metric]][best],digits=5),").")
  }
  write_table(stationary,"Stationary_reference_scores")
  write_table(meta,"Consecutive_climate_predictors")
  write_table(splits,"Observation_split_years")
  write_table(cbind(annual,as.data.frame(dat$X,check.names=FALSE)),"Common_annual_predictor_inputs")
  utils::write.csv(scores,file.path(out_dir,goat_predictor_file("scores")),row.names=FALSE,na="")
  write_table(winner,"Selected_predictor")
  # The downstream production model deliberately remains precipitation-specific.
  # Never silently calibrate a different predictor or change the rolling width.
  focus_screen_require_precip(winner)
  stopifnot(!is.null(chosen_transfer),!is.null(chosen_geometry))
  paired <- goat_screen_comparison(annual,train,target,bank,chosen_transfer,chosen_geometry,baseline,directions)
  write_table(paired$held,"Selected_predictor_common_record_scores")
  screen <- list(meta=meta,splits=splits,scores=scores,stationary=stationary,winner=winner,paired=paired)
  focus_screen_assert_comparison(screen,paired)
  writeLines(c(GOAT_PREDICTOR_SCREEN_ID,
    sprintf("All %d predictors (78 consecutive monthly intervals for each of four variables) use exactly the same complete water years, chronological halves and paired bootstrap year draws. Both panels of Figure 02d use this identical record and shared uncertainty estimates.",goat_predictor_count()),
    "Predictors: total precipitation, mean minimum temperature, mean maximum temperature and mean temperature. Daily precipitation and daily minimum and maximum air temperatures match the available CanDCS-M6 inputs. Daily mean temperature is calculated as (Tmin + Tmax)/2. Temperatures are converted to Kelvin (Celsius + 273.15) before aggregation and estimation of L-moments. Precipitation is summed and each temperature metric is averaged over all days in the selected interval.",
    "All coefficients use early discharge and predictor only; beta=Q0*P0/(P0^2+Var_bootstrap(P0)), lambda=1. Recompute beta and its exact empirical-bootstrap/delta penalty variance in each paired training resample. Transfer=Q0+beta*(P1-P0); resample later predictor ratios without using later discharge in the coefficient or prediction.",
    "Observed later discharge determines the common comparison covariance and scores only. Covariance of predictions and transfer coefficients uses only complete admissible transferred ratio triplets. Inadmissible central predictions are not scored. Rejected draws are counted and are not replaced. No denominator floor, covariance jitter or ratio clipping.",
    "Jaccard compares nominal 50% and 95% joint ellipsoids; Mahalanobis distance uses the same observed covariance for every predictor and stationarity. Temperature L-CV is defined on the Kelvin scale.",
    "Select among admissible candidates with finite scores by maximum J50, then maximum J95, then minimum Mahalanobis distance (predictor ID resolves any remaining exact tie). The selected predictor panel reuses the screen's exact point estimates, covariance and scores. These are coefficient-held-out comparisons, not independent validation after predictor selection.",
    "After selection, August–September precipitation alone uses its complete paired record for split-optimized calibration (Figure 02e) and subsequent projections. The common-record selection results do not use the extra paired years. The rolling width remains half of the full paired precipitation record, not half of the common predictor record."),
    file.path(out_dir,"Discovery_screen_methods.txt"))
  screen
}

# Show all 78 consecutive-month ranges for each of the four predictor families.
# Coordinates refer to months of the October–September water year.
focus_predictor_screen_figure <- function(analysis, out_pdf=NULL, out_png=NULL, embedded=FALSE) {
  d <- analysis$scores
  meta <- analysis$meta[match(d$Predictor,analysis$meta$Predictor),]
  ok <- with(d,BasicBounds %in% TRUE & is.finite(Jaccard50) & is.finite(Jaccard95) & is.finite(DistanceToObserved))
  stopifnot(nrow(d)==goat_predictor_count(),!anyNA(meta$Predictor),all(table(meta$Family)==78L),
    all(meta$Unit==ifelse(meta$Family=="P","mm","K")))
  metrics <- c("Jaccard50","Jaccard95","DistanceToObserved")
  spec <- goat_predictor_spec()
  families <- stats::setNames(spec$PlotLabel,spec$Family)
  months <- month.abb[c(10:12,1:9)]
  edges <- list(c(0,1,5,10,20,35),c(0,1,5,10,20,35),c(1,2,3,5,8,12))
  keys <- list(c("0",">0–1","1–5","5–10","10–20","20–35",">35"),
               c("0",">0–1","1–5","5–10","10–20","20–35",">35"),
               c("≤1","1–2","2–3","3–5","5–8","8–12",">12"))
  base <- analysis$stationary
  stopifnot(nrow(base)==1L)
  draw <- function() {
    if(!embedded) graphics::par(mar=rep(0,4),oma=rep(0,4),family=paper_font(),xaxs="i",yaxs="i")
    graphics::plot.new(); graphics::plot.window(c(0,1418),c(869,0),xaxs="i",yaxs="i")
    tx <- function(x,y,txt,cex=.82,adj=0,font=1) graphics::text(x,y,txt,adj=c(adj,.5),cex=cex,font=font,col="black")
    x0 <- 170+310*(seq_along(families)-1L); dx <- 22.5; dy <- 15.8
    for(j in seq_along(families)) tx(x0[j]+6*dx,18,families[j],.95,.5,2)
    for(i in seq_along(metrics)) {
      top <- c(52,307,562)[i]; metric <- metrics[i]
      pal <- paper_score_palette; if(i==3L) pal <- rev(pal)
      tx(8,top+7,c("J50 (%)","J95 (%)","D")[i],.95,0,2)
      tx(8,top+186,if(i<3L) "Higher is closer" else "Lower is closer",.70)
      for(k in 1:7) {
        y <- top+29+(k-1)*18
        graphics::rect(9,y-6,25,y+6,col=pal[k],border="gray45",lwd=.55)
        tx(32,y,keys[[i]][k],.76)
      }
      tx(8,top+169,sprintf("Stationary: %.2f",base[[metric]]),.73)
      for(j in seq_along(families)) {
        x <- x0[j]; ids <- which(meta$Family==names(families)[j])
        for(k in 1:12) {
          # Vertical column labels keep all twelve months legible.
          graphics::text(x+(k-.5)*dx,top-4,months[k],
                         adj=c(0,.5),srt=90,cex=.60,col="black")
          tx(x-4,top+(k-.5)*dy,months[k],.60,1)
        }
        for(k in ids) {
          xx <- x+(meta$EndWY[k]-1)*dx; yy <- top+(meta$StartWY[k]-1)*dy
          fill <- if(ok[k]) pal[cut(d[[metric]][k],c(-Inf,edges[[i]],Inf),labels=FALSE)] else "white"
          graphics::rect(xx,yy,xx+dx,yy+dy,col=fill,border="gray60",lwd=.45)
          if(!ok[k]) graphics::segments(xx+2,yy+dy-2,xx+dx-2,yy+2,col="gray50",lwd=.65)
          if(d$Predictor[k]=="P_08_09") graphics::rect(xx+.5,yy+.5,xx+dx-.5,yy+dy-.5,col=NA,border="black",lwd=1.8)
        }
      }
    }
    graphics::rect(174,791,189,804,border="black",lwd=1.5)
    tx(196,798,"Aug–Sep precipitation",.82)
    graphics::rect(465,791,480,804,border="gray60")
    graphics::segments(467,802,478,793,col="gray50")
    # Distinguish the actual hatch reason in this run; retain an accurate
    # legend if a future dataset contains a non-finite score.
    undefined_scores <- any(!is.finite(d$Jaccard50) | !is.finite(d$Jaccard95) |
                            !is.finite(d$DistanceToObserved))
    hatch_label <- if(undefined_scores) "Inadmissible ratios / undefined scores" else
      "Theoretically inadmissible ratios"
    tx(487,798,hatch_label,.82)
    tx(1413,798,"Month",.82,1)
    # The admissibility equations belong in the manuscript text, not the plot.
  }
  if(embedded) return(draw())
  paper_export(draw,out_pdf,out_png,14.18,8.4)
}

focus_screen_split_label <- function(screen) {
  b <- screen$stationary
  stopifnot(nrow(b)==1L)
  sprintf("Fit: %d–%d (n=%d); test: %d–%d (n=%d)",
    b$FitStartYear,b$FitEndYear,b$FitN,b$StartYear,b$EndYear,b$EvaluateN)
}

focus_screen_and_transfer_figure <- function(screen, paired, out_pdf, out_png=NULL, optimized=FALSE) {
  standalone <- is.null(screen)
  stopifnot(standalone==optimized)
  if(!optimized)focus_screen_assert_comparison(screen,paired)
  transfer_label <- if(optimized) "Optimized" else "Transfer"
  ids <- c("GOAT_OBS","P_08_09","GOAT_STATIONARY")
  z <- paired$held[match(ids,paired$held$PredictorID),,drop=FALSE]
  stopifnot(identical(z$PredictorID,ids))
  # The non-optimized panel uses the exact common-record screen estimates.
  # The separate optimized figure uses the full selected-predictor record.
  m <- as.matrix(z[2:3,c("Jaccard50","Jaccard95","Distance"),drop=FALSE])
  stopifnot(identical(dim(m),c(2L,3L)),all(is.finite(m)))
  roles <- c("observed","transfer","baseline"); st <- orb_style(roles)
  draw <- function() {
    graphics::par(mar=rep(0,4),oma=rep(0,4),family=paper_font(),xaxs="i",yaxs="i",bg="white")
    graphics::plot.new(); graphics::plot.window(if(standalone)c(.57,1)else c(0,1),c(0,1))
    tx <- function(x,y,s,cex=.90,adj=0,font=1) graphics::text(x,y,s,cex=cex,adj=c(adj,.5),font=font,col="black")
    if(!standalone) {
      tx(.025,.973,"(a) Historical predictor screen",1.12,0,2)
      tx(.025,.935,focus_screen_split_label(screen),.84)
    }
    tx(.585,.973,if(optimized)"Full-record precipitation calibration"else "(b) Precipitation transfer (common record)",1.12,0,2)
    fit <- paired$splits$Year[paired$splits$Block=="Training"]
    test <- paired$splits$Year[paired$splits$Block==(if(optimized)"Selection"else "Test")]
    stopifnot(length(fit)>0L,length(test)>0L)
    tx(.585,.935,sprintf("Fit: %d–%d (n=%d); %s: %d–%d (n=%d)",min(fit),max(fit),length(fit),if(optimized)"select"else "test",min(test),max(test),length(test)),.84)
    # One key for both confidence levels, with line types and centre symbols.
    labels <- c("Measured",transfer_label,"Stationary")
    for(i in 1:3) {
      x <- c(.59,.725,.86)[i]
      graphics::segments(x,.47,x+.022,.47,col=st$ink[i],lty=st$lty[i],lwd=1.2)
      graphics::points(x+.011,.47,pch=st$pch[i],col=st$marker_col[i],bg=st$marker_bg[i],cex=.76)
      tx(x+.027,.47,labels[i],.82)
    }
    # Three separate axes avoid mixing percentage and distance scales.
    # Dark blue = transfer, muted red = stationary; the same scores as the ellipsoids.
    plot_x <- c(.617,.746,.875); w <- .103
    baseline_y <- .195; top_y <- .386
    score_labels <- c("J50 (%)","J95 (%)","D")
    if(standalone) score_labels <- paste0("(",letters[3:5],") ",score_labels)
    limits <- c(100,100,max(1,max(pretty(c(0,max(m[,3L])),n=3L))))
    for(j in 1:3){
      x <- plot_x[j]; cap <- limits[j]
      tx(x+w/2,.422,score_labels[j],.91,.5,2)
      ticks <- pretty(c(0,cap),n=3L);ticks<-ticks[ticks>=0&ticks<=cap]
      yt <- function(v)baseline_y+(top_y-baseline_y)*v/cap
      for(t in ticks){
        tx(x-.005,yt(t),format(t,trim=TRUE),.64,1)
      }
      bx <- x+w*c(.25,.75)
      bw <- .024
      graphics::rect(bx-bw/2,baseline_y,bx+bw/2,yt(m[,j]),col=st$ink[c(2,3)],border=NA)
      graphics::segments(x,baseline_y,x+w,baseline_y,col="black",lwd=.65)
      tx(bx[1],.169,transfer_label,.68,.5)
      tx(bx[2],.169,"Stationary",.68,.5)
      for(k in 1:2) tx(bx[k],yt(m[k,j])+.008,sprintf("%.1f",m[k,j]),.68,.5)
    }
    tx(.585,.112,"Family surfaces:",.82)
    lighten_col <- function(col, mix=.58) {
      rgb <- grDevices::col2rgb(col)/255
      out <- rgb*(1-mix) + mix
      grDevices::rgb(out[1], out[2], out[3])
    }
    legend_family_cols <- vapply(theory_surface_style$colours, lighten_col, character(1))
    for(i in seq_along(legend_family_cols)) {
      x <- .694+(i-1)*.060
      graphics::rect(x,.103,x+.014,.120,col=legend_family_cols[i],border="gray45",lwd=.5)
      tx(x+.017,.112,names(legend_family_cols)[i],.72)
    }
    if(!standalone) {
      graphics::par(fig=c(.018,.57,.030,.910),mar=rep(0,4),new=TRUE,ps=10,cex=1)
      focus_predictor_screen_figure(screen,embedded=TRUE)
    }
    graphics::par(fig=if(standalone)c(.023,.986,.505,.908)else c(.580,.994,.505,.908),mar=rep(0,4),new=TRUE,ps=10,cex=1)
    focused_observed$cc_joint_plot(paired$held,paired$theory,
      panel_ids=if(standalone) letters[1:2] else NULL)
  }
  paper_export(draw,out_pdf,out_png,if(standalone)6.665 else 19.5,8.6)
}

# Test a distributional mean on complete, held-out seasons using the fitted
# historical correction. For free-running GCMs, compare period means.
focus_l1_evaluation_tables <- function(data_dir, out_dir, B=GOAT_RESAMPLES, members_all=NULL, exclusion_dir=NULL) {
  read_table <- function(name) utils::read.csv(file.path(data_dir,name),stringsAsFactors=FALSE)
  flow <- read_table("Observed/Annual_observed_and_weather_driven_minima.csv")
  members <- if(is.null(members_all))read_table("Future/Future_annual_source_values.csv")else members_all
  split <- read_table("Future/QDM_training_years.csv")
  arrow <- read_table("Observed/Arrow_extension_annual.csv")
  traces <- read_table("Goat_flow_calibration_window_traces.csv")
  extension <- read_table("Observed/Arrow_extension_calibration_window_L1.csv")
  fit_years <- split$Year[split$Period=="Fit"]
  target_years <- split$Year[split$Period=="Held out"]
  stopifnot(!length(intersect(fit_years,target_years)),max(fit_years)<min(target_years),
            !anyDuplicated(split$Year))
  extract <- function(years, values, available) {
    v <- values[match(years,available)]
    if(any(!is.finite(v)))stop("Missing annual minimum in the L1 evaluation.")
    v
  }
  obs_fit <- extract(fit_years,flow$Goat,flow$Year)
  obs <- extract(target_years,flow$Goat,flow$Year)
  qdm_mean <- function(raw, calibration) {
    p <- (rank(raw,ties.method="average")-.5)/length(raw)
    q <- function(x) stats::quantile(x,p,names=FALSE,type=5)
    denominator <- q(calibration)
    if(any(denominator<=0))stop("Non-positive denominator in multiplicative QDM.")
    mean(raw*q(obs_fit)/denominator)
  }
  set_seed <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if(set_seed) prior_seed <- get(".Random.seed",.GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if(set_seed) assign(".Random.seed",prior_seed,.GlobalEnv) else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
  },add=TRUE)
  set.seed(526104L,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  n <- length(target_years)
  obs_idx <- matrix(sample.int(n,n*B,replace=TRUE),nrow=n)
  obs_draw <- colMeans(matrix(obs[obs_idx],nrow=n))
  measured <- mean(obs)
  ci <- function(v) as.numeric(stats::quantile(v,c(.025,.975),names=FALSE))
  records <- split(members,members$Series)
  records <- c(list(data.frame(Series="PNWNAmet VIC",Model="PNWNAmet",Scenario="weather",Year=flow$Year,RawVIC=flow$VIC)),records)
  results <- do.call(rbind,lapply(records,function(d) {
    calibration <- extract(fit_years,d$RawVIC,d$Year)
    v <- extract(target_years,d$RawVIC,d$Year)
    is_weather <- identical(d$Scenario[1L],"weather")
    idx <- if(is_weather) obs_idx else matrix(sample.int(n,n*B,replace=TRUE),nrow=n)
    resampled <- apply(idx,2,function(i) qdm_mean(v[i],calibration))
    adj <- qdm_mean(v,calibration)
    limits <- ci(resampled)
    diff_limits <- ci(resampled-obs_draw)
    data.frame(Series=d$Series[1],Model=d$Model[1],Scenario=d$Scenario[1],
       TrainingN=length(fit_years),TrainingYears=paste(fit_years,collapse=" "),TestN=n,TestYears=paste(target_years,collapse=" "),
       MeasuredL1=measured,RawL1=mean(v),QDML1=adj,RawBias=mean(v)-measured,QDMBias=adj-measured,
       RawBiasPct=100*(mean(v)/measured-1),QDMBiasPct=100*(adj/measured-1),
       QDMLower95=limits[1],QDMUpper95=limits[2],BiasLower95=diff_limits[1],BiasUpper95=diff_limits[2],
       ObservedLower95=ci(obs_draw)[1],ObservedUpper95=ci(obs_draw)[2],
       BootstrapDraws=B,Closer=abs(adj-measured)<abs(mean(v)-measured))
  }))
  # Evaluate Arrow QDM and weather QDM on the exact shared held-out years.
  ay <- intersect(arrow$Year[arrow$FitRole=="Held out"],target_years)
  v <- extract(ay,flow$VIC,flow$Year)
  arrow_ref <- focus_arrow_qdm_reference(arrow)
  arrow_target <- extract(ay,arrow$Arrow,arrow$Year)
  a <- focus_arrow_qdm_values(arrow_target,arrow_ref$goat,arrow_ref$arrow)$Corrected
  m <- extract(ay,flow$Goat,flow$Year)
  weather_fit <- extract(fit_years,flow$VIC,flow$Year)
  # Arrow's target seasons are bootstrapped with its own QDM calibration fixed.
  # Retain the shared-period PNWNAmet point estimates for numerical comparison;
  # its plotted bootstrap interval is already calculated in the VIC evaluation.
  arrow_idx <- matrix(sample.int(length(ay),length(ay)*B,replace=TRUE),nrow=length(ay))
  arrow_limits <- ci(apply(arrow_idx,2L,function(i)
    mean(focus_qdm_values(arrow_target[i],arrow_ref$goat,arrow_ref$arrow))))
  comparison <- data.frame(Years=paste(ay,collapse=" "),N=length(ay),First=min(ay),Last=max(ay),
    MeasuredL1=mean(m),RawArrowL1=mean(arrow_target),ArrowL1=mean(a),
    RawVICL1=mean(v),QDMVICL1=qdm_mean(v,weather_fit),
    ArrowQDMLower95=arrow_limits[1L],ArrowQDMUpper95=arrow_limits[2L],BootstrapDraws=B)
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  if(!is.null(exclusion_dir)) {
    dir.create(exclusion_dir,recursive=TRUE,showWarnings=FALSE)
    utils::write.csv(results,file.path(exclusion_dir,"All_models_Historical_heldout_L1.csv"),row.names=FALSE)
  }
  utils::write.csv(results,file.path(out_dir,"Historical_heldout_L1.csv"),row.names=FALSE)
  changes <- do.call(rbind,lapply(records,function(d) {
    raw_fit <- extract(fit_years,d$RawVIC,d$Year)
    target <- results[results$Series==d$Series[1],]
    fitted <- qdm_mean(raw_fit,raw_fit)
    data.frame(Series=target$Series,Model=target$Model,Scenario=target$Scenario,MeasuredFitL1=mean(obs_fit),
      MeasuredHeldoutL1=measured,QDMFitL1=fitted,QDMHeldoutL1=target$QDML1,
      ObservedChange=measured-mean(obs_fit),QDMChange=target$QDML1-fitted)
  }))
  utils::write.csv(changes,file.path(out_dir,"L1_calibration_to_holdout_change.csv"),row.names=FALSE)
  utils::write.csv(comparison,file.path(out_dir,"Shared_Arrow_weather_heldout_L1.csv"),row.names=FALSE)
  l1 <- rbind(traces[c("Series","Model","Scenario","StartYear","EndYear","Years","L1")],
              extension[c("Series","Model","Scenario","StartYear","EndYear","Years","L1")])
  utils::write.csv(l1,file.path(out_dir,"Full_record_rolling_L1.csv"),row.names=FALSE)
  invisible(l1)
}

# QDM correction and held-out L1 skill use matched seasons in each design.
focus_arrow_baseline <- function(data_dir, out_dir) {
  rd <- function(path) utils::read.csv(file.path(data_dir,path),stringsAsFactors=FALSE)
  annual <- rd("Observed/Arrow_extension_annual.csv")
  calibration <- rd("Observed/Arrow_extension_calibration.csv")
  vic_scores <- utils::read.csv(file.path(out_dir,"Historical_heldout_L1.csv"),stringsAsFactors=FALSE)
  common <- utils::read.csv(file.path(out_dir,"Shared_Arrow_weather_heldout_L1.csv"),stringsAsFactors=FALSE)
  flow <- rd("Observed/Annual_observed_and_weather_driven_minima.csv")
  reference <- focus_arrow_qdm_reference(annual)
  pairs <- annual[annual$Year %in% c(reference$years,reference$test_years),
                  c("Year","FitRole","Goat","Arrow")]
  pairs <- pairs[order(pairs$Year),]
  train <- pairs[pairs$FitRole=="Fitting",]
  test <- pairs[pairs$FitRole=="Held out",]
  stopifnot(!anyDuplicated(pairs$Year),all(is.finite(c(pairs$Goat,pairs$Arrow))),
            max(train$Year)<min(test$Year),nrow(calibration)==1L,nrow(common)==1L,
            identical(as.integer(train$Year),as.integer(reference$years)),
            calibration$Method=="Multiplicative QDM")
  pairs$ArrowQDM <- pairs$QDMTargetProbability <- NA_real_
  for (block in c("Fitting","Held out")) {
    id <- which(pairs$FitRole==block)
    corrected <- focus_arrow_qdm_values(pairs$Arrow[id],reference$goat,reference$arrow)
    pairs$ArrowQDM[id] <- corrected$Corrected
    pairs$QDMTargetProbability[id] <- corrected$Probability
  }
  test <- pairs[pairs$FitRole=="Held out",]
  read_years <- function(x) as.integer(strsplit(x," ",fixed=TRUE)[[1L]])
  measured <- function(years) {
    x <- flow$Goat[match(years,flow$Year)]
    if(any(!is.finite(x))) stop("Missing measured Goat minimum in the stationary comparison.")
    mean(x)
  }
  score <- function(model,scenario,method,design,fit_years,years,estimate) {
    target <- measured(years)
    baseline <- measured(fit_years)
    base_bias <- baseline-target
    bias <- estimate-target
    data.frame(Model=model,Scenario=scenario,Method=method,Evaluation=design,
      FitN=length(fit_years),FitStart=min(fit_years),FitEnd=max(fit_years),FitYears=paste(fit_years,collapse=" "),
      N=length(years),Start=min(years),End=max(years),Years=paste(years,collapse=" "),
      MeasuredL1=target,StationaryL1=baseline,PredictedL1=estimate,Bias=bias,
      PercentBias=100*bias/target,StationaryBias=base_bias,
      AbsoluteBiasReduction=abs(base_bias)-abs(bias),
      PercentAbsoluteBiasReduction=if(abs(base_bias)>0) 100*(1-abs(bias/base_bias)) else NA_real_,
      CloserThanStationary=abs(bias)<abs(base_bias),stringsAsFactors=FALSE)
  }
  arrow_score <- score("Arrow Creek","arrow","QDM","Arrow holdout",train$Year,test$Year,mean(test$ArrowQDM))
  vic <- do.call(rbind,lapply(seq_len(nrow(vic_scores)),function(i) {
    z <- vic_scores[i,]
    fit_years <- read_years(z$TrainingYears)
    years <- read_years(z$TestYears)
    stopifnot(!length(intersect(fit_years,years)),max(fit_years)<min(years),
              abs(measured(years)-z$MeasuredL1)<1e-8)
    rbind(score(z$Model,z$Scenario,"QDM","VIC holdout",fit_years,years,z$QDML1),
          score(z$Model,z$Scenario,"Raw VIC","VIC holdout",fit_years,years,z$RawL1))
  }))
  weather <- vic[vic$Scenario=="weather" & vic$Method=="QDM",]
  shared_years <- read_years(common$Years)
  arrow_shared <- focus_arrow_qdm_values(test$Arrow[match(shared_years,test$Year)],
                                         reference$goat,reference$arrow)$Corrected
  shared_arrow <- score("Arrow Creek","arrow","QDM","Shared holdout",train$Year,shared_years,
                        mean(arrow_shared))
  shared_weather <- score("PNWNAmet","weather","QDM","Shared holdout",read_years(weather$FitYears),shared_years,common$QDMVICL1)
  raw_shared <- score("PNWNAmet","weather","Raw VIC","Shared holdout",read_years(weather$FitYears),shared_years,common$RawVICL1)
  stopifnot(all(shared_years %in% test$Year),all(shared_years %in% read_years(weather$Years)),
            "RawArrowL1" %in% names(common),
            is.finite(common$RawArrowL1),
            abs(mean(test$Arrow[match(shared_years,test$Year)])-common$RawArrowL1)<1e-8,
            abs(shared_arrow$PredictedL1-common$ArrowL1)<1e-8,
            abs(shared_arrow$MeasuredL1-common$MeasuredL1)<1e-8)
  # Ensemble error is the error of the mean member estimate, not the mean of
  # absolute member errors. Export both without replacing individual records.
  ensemble <- do.call(rbind,lapply(c("ssp245","ssp585"),function(s) {
    g <- vic[vic$Scenario==s & vic$Method=="QDM",]
    stopifnot(length(unique(g$Years))==1L,length(unique(g$FitYears))==1L)
    z <- score("Ensemble",s,"QDM","VIC holdout",read_years(g$FitYears[1L]),
               read_years(g$Years[1L]),mean(g$PredictedL1))
    z
  }))
  scores <- rbind(arrow_score,vic,ensemble,shared_arrow,shared_weather,raw_shared)
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(scores,file.path(out_dir,"L1_stationary_baseline_scores.csv"),row.names=FALSE,na="")
  utils::write.csv(pairs,file.path(out_dir,"Arrow_Goat_annual_QDM_pairs.csv"),row.names=FALSE)
  utils::write.csv(calibration,file.path(out_dir,"Arrow_Goat_QDM_calibration.csv"),row.names=FALSE)

  gcm <- scores[scores$Scenario %in% c("ssp245","ssp585") & scores$Method=="QDM",]
  stopifnot(nrow(gcm)>0L,length(unique(gcm$Years))==1L,length(unique(gcm$FitYears))==1L)
  invisible(list(scores=scores,calibration=calibration,pairs=pairs))
}

# Results lifecycle: only the latest complete manuscript run is kept in New/.
# Existing timestamped runs (including legacy standalone GOF runs) are archived
# without deleting their contents. Never move unrelated directories or files.
# ============================================================================
# Output lifecycle and shared QDM/flow calculations
# ============================================================================
results_init <- function(root) {
  for (p in c(root,file.path(root,"New"),file.path(root,"Old"))) {
    if (!dir.exists(p) && !dir.create(p,recursive=TRUE,showWarnings=FALSE))
      stop("Cannot create results folder: ",p,call.=FALSE)
  }
  normalizePath(root,mustWork=TRUE)
}

results_lock <- function(root,expr) {
  root <- results_init(root)
  lock <- file.path(root,".results_publish_lock")
  if (!dir.create(lock,showWarnings=FALSE))
    stop("Results are being updated by another process (or a stale lock exists): ",lock,
         ". Remove a stale lock only after confirming that no process is publishing results.",call.=FALSE)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  force(expr)
}

results_run_dirs <- function(root) {
  # New first breaks an exact timestamp tie in favour of the already published run.
  paths <- unlist(lapply(c(file.path(root,"New"),root),function(p) {
    x <- list.files(p,pattern="^Results_[0-9]{8}_[0-9]{6}$",full.names=TRUE)
    x[dir.exists(x)]
  }),use.names=FALSE)
  if (!length(paths)) return(character())
  normalizePath(paths,mustWork=TRUE)
}

results_is_analysis <- function(p) {
  dir.exists(file.path(p,"Figures")) && dir.exists(file.path(p,"Tables")) &&
    file.exists(file.path(p,"Goat_River_Focused_Figures.pdf")) &&
    file.exists(file.path(p,"Figure_index.csv"))
}

results_unique_archive <- function(parent,name) {
  if (!dir.exists(parent) && !dir.create(parent,recursive=TRUE,showWarnings=FALSE))
    stop("Cannot create archive folder: ",parent,call.=FALSE)
  candidate <- file.path(parent,name)
  i <- 0L
  while (file.exists(candidate)) {
    i <- i+1L
    candidate <- file.path(parent,sprintf("%s_archived_%03d",name,i))
  }
  candidate
}

results_move <- function(from,to) {
  if (file.exists(to) || !file.rename(from,to))
    stop("Cannot move results (source retained if move failed): ",from," -> ",to,call.=FALSE)
  invisible(to)
}

results_keep_latest <- function(root,keep) {
  root <- results_init(root)
  keep <- normalizePath(keep,mustWork=TRUE)
  if (!results_is_analysis(keep)) stop("Not a completed manuscript run: ",keep,call.=FALSE)
  runs <- results_run_dirs(root)
  if (!keep %in% runs) stop("Latest run is not in the managed Results folders: ",keep,call.=FALSE)
  # Migrate the selected legacy run to New, if needed. Move any exact-name
  # collision out of the way first, preserving the other run in Old.
  target <- file.path(root,"New",basename(keep))
  if (!identical(keep,target)) {
    if (file.exists(target)) {
      if (!dir.exists(target)) stop("Results path is occupied by a file: ",target,call.=FALSE)
      results_move(target,results_unique_archive(file.path(root,"Old"),basename(target)))
    }
    results_move(keep,target)
    keep <- normalizePath(target,mustWork=TRUE)
  }
  for (p in setdiff(results_run_dirs(root),keep)) {
    dest <- results_unique_archive(file.path(root,"Old"),basename(p))
    results_move(p,dest)
    message("Archived previous run: ",dest)
  }
  invisible(keep)
}

# Allocate a name unused across New, Old and the legacy Results root.
# --out remains an explicit custom destination outside the default rotation.
focus_timestamped_results <- function(parent = file.path(goat$ms_rscript_folder(), "Results")) {
  parent <- results_init(parent)
  start <- Sys.time()
  for (i in 0:120) {
    name <- paste0("Results_",format(start+i,"%Y%m%d_%H%M%S"))
    if (!any(file.exists(file.path(c(parent,file.path(parent,"New"),file.path(parent,"Old")),name))))
      return(file.path(parent,"New",name))
  }
  stop("Could not find an unused Results_YYYYMMDD_HHMMSS folder name.")
}

focus_duration_tau_transfer <- function(input_root,data_dir,out_pdf) {
  if(!exists("fits",goat_tau_state,inherits=FALSE) ||
     !all(c("1","5","7")%in%names(goat_tau_state$fits)))
    stop("Regularized duration calibration must be initialized before its evaluation.")
  fits <- goat_tau_state$fits[c("1","5","7")]
  reference <- fits[["5"]]
  for(fit in fits)stopifnot(identical(fit$train_years,reference$train_years),
    identical(fit$test_years,reference$test_years),
    identical(fit$year_draws$train,reference$year_draws$train),
    identical(fit$year_draws$late,reference$year_draws$late))
  out <- file.path(data_dir,"Duration_tau_transfer")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write <- function(x,name)utils::write.csv(x,file.path(out,name),row.names=FALSE,na="")
  directions <- historical$ms_hist_regional_directions()
  score_rows <- covariance_rows <- coefficient_rows <- list()
  for(day in c(1L,5L,7L)) {
    fit <- fits[[as.character(day)]]
    s <- goat_tau_scores(fit,directions)
    method <- c(observed="Measured",climate="Transfer",stationary="Stationary")[s$Type]
    meta <- data.frame(Design="Paired Aug–Sep split-period calibration",Days=day,
      FitN=fit$ntrain,TestN=fit$ntest,FitFirst=min(fit$train_years),FitLast=max(fit$train_years),
      TestFirst=min(fit$test_years),TestLast=max(fit$test_years),
      FitYears=paste(fit$train_years,collapse=" "),TestYears=paste(fit$test_years,collapse=" "))
    score_rows[[as.character(day)]] <- cbind(meta[rep(1L,nrow(s)),,drop=FALSE],
      data.frame(Method=unname(method),LCV=s$Pred2,Lskewness=s$Pred3,Lkurtosis=s$Pred4,
        ObservedLCV=s$Obs2,ObservedLskewness=s$Obs3,ObservedLkurtosis=s$Obs4,
        ValidLMRatios=s$PassBasicDischargeBounds,LMRatioIssue=s$LMRatioIssue,
        ScoreDefined=is.finite(s$Distance)&is.finite(s$Jaccard50)&is.finite(s$Jaccard95),
        ScoreIssue="",J50=s$Jaccard50,J95=s$Jaccard95,D=s$Distance,
        IndependentValidation=FALSE,OuterBootstrap=fit$settings$B,
        CoefficientCandidates=fit$settings$candidates,
        FailedBootstrapSelections=sum(nzchar(fit$diagnostics$Failure))))
    covariance_rows[[as.character(day)]] <- cbind(meta[rep(1L,nrow(s)),,drop=FALSE],
      Method=unname(method),s[c("Cov22","Cov23","Cov24","Cov33","Cov34","Cov44")])
    coefficient_rows[[as.character(day)]] <- cbind(meta[rep(1L,3L),,drop=FALSE],
      Ratio=goat_tau_ratio_names,GoatFitRatio=as.numeric(fit$point$q_train),
      PrecipFitRatio=as.numeric(fit$point$p_train),Multiplier=as.numeric(fit$beta),
      PrecipVariance=as.numeric(fit$point$train_p_variance),Lambda=fit$settings$lambda,
      SelectedBootstrap=fit$point$selected_index,IndependentValidation=FALSE)
    if(day!=5L)goat_tau_write_evaluation(fit,file.path(out,paste0(day,"_day")))
  }
  scores <- do.call(rbind,score_rows)
  coefficients <- do.call(rbind,coefficient_rows)
  covariance <- do.call(rbind,covariance_rows)
  annual <- if(exists("duration_annual",goat_tau_state,inherits=FALSE))
    goat_tau_state$duration_annual else data.frame(Year=reference$annual$Year,
      Min1=fits[["1"]]$annual$Goat,Min5=reference$annual$Goat,
      Min7=fits[["7"]]$annual$Goat,P_08_09=reference$annual$P_08_09)
  years <- data.frame(Design="Paired Aug–Sep split-period calibration",Year=reference$annual$Year,
    Block=ifelse(reference$annual$Year%in%reference$train_years,"Training","Selection"))
  write(annual,"Annual_paired_1_5_7_day_minima.csv")
  write(years,"Calibration_evaluation_years.csv")
  write(coefficients,"Duration_scaling_coefficients.csv")
  write(scores,"Duration_transfer_scores.csv")
  write(covariance,"Duration_ratio_covariances.csv")
  if(!is.null(out_pdf)) {
    s <- scores[scores$Method%in%c("Transfer","Stationary"),,drop=FALSE]
    durations <- c(1L,5L,7L);methods <- c("Transfer","Stationary")
    colors <- c("#315B76","#8C4E43")
    paper_pdf(out_pdf,width=9.4,height=3.7)
    tryCatch({
      graphics::par(mfrow=c(1L,3L),mar=c(4.1,3.8,2.3,.7),oma=rep(0,4L),
        mgp=c(2.25,.65,0),tcl=-.22,bty="l")
      labs <- c(J50="J50 (%)",J95="J95 (%)",D="Mahalanobis distance")
      for(metric in names(labs)) {
        values <- vapply(durations,function(day) {
          z <- s[s$Days==day,,drop=FALSE];z[[metric]][match(methods,z$Method)]
        },numeric(2L))
        top <- if(metric!="D")100 else max(1,pretty(c(0,values[is.finite(values)]),n=4L))
        plotted <- values;plotted[!is.finite(plotted)] <- 0
        centres <- graphics::barplot(plotted,beside=TRUE,col=colors,border=NA,
          names.arg=paste0(durations,"-day"),ylim=c(0,top*1.10),ylab=labs[[metric]],
          cex.names=.85,las=1,main=paste0("(",letters[match(metric,names(labs))],")"))
        graphics::text(centres,ifelse(is.finite(values),plotted,0)+top*.035,
          labels=ifelse(is.finite(values),sprintf(if(metric=="D")"%.2f"else"%.1f",values),"NA"),cex=.76)
        if(metric=="J50")graphics::legend("topright",legend=methods,fill=colors,border=NA,bty="n",cex=.79)
      }
    },finally=grDevices::dev.off())
  }
  writeLines(c("REGULARIZED DURATION-SPECIFIC SPLIT-PERIOD CALIBRATION",
    sprintf("All three durations use the same paired August–September record, %d training seasons and %d later selection seasons, and identical outer bootstrap year draws.",reference$ntrain,reference$ntest),
    "Each duration selects its own joint L-CV, L-skewness and L-kurtosis coefficient triplet by minimum Mahalanobis distance. No component-wise combination of different winning bootstrap samples is used.",
    "Outer resampling repeats coefficient selection and propagates training-anchor, coefficient and precipitation uncertainty. The common bootstrap indices preserve dependence between duration-specific estimates.",
    "The later observed discharge selects the coefficients, so these scores describe calibration rather than independent held-out performance.",
    "The five-day full bootstrap audit is in ../Observed/Regularized_tau_*; the one- and seven-day audits are in the corresponding subdirectories.",
    "No probability distribution is fitted in this ratio-transfer comparison."),file.path(out,"Methods.txt"))
  message("Regularized duration comparisons use the common ",reference$ntrain,"/",reference$ntest,
    " split and shared outer bootstrap years.")
  print(scores[scores$Method!="Measured",c("Days","Method","FitN","TestN","J50","J95","D")],row.names=FALSE)
  invisible(list(scores=scores,coefficients=coefficients,covariance=covariance,years=years))
}


# Multiplicative QDM mean for each row. Sorting the target is harmless because
# the mean is permutation invariant. Average ranks are retained for target ties.
# Type-5 reference quantiles are linearly interpolated in vectorized row batches.
focus_flow_qdm_batch <- function(raw_target, obs_ref, model_ref) {
  all_x <- list(raw_target=raw_target,obs_ref=obs_ref,model_ref=model_ref)
  ok <- vapply(all_x,function(x) is.matrix(x) && is.numeric(x) &&
                 nrow(x)>=1L && ncol(x)>=1L && all(is.finite(x)),logical(1L))
  if (!all(ok)) stop("QDM batches require finite numeric matrices.")
  B <- nrow(raw_target)
  if (nrow(obs_ref)!=B || nrow(model_ref)!=B)
    stop("Target and reference QDM batches must have identical row counts.")
  target <- t(apply(raw_target,1L,sort.int,method="quick"))
  # apply simplifies a one-column matrix to a vector; preserve B x 1 explicitly.
  if (ncol(raw_target)==1L) target <- matrix(raw_target,nrow=B,ncol=1L)
  nrank <- ncol(raw_target)
  first <- last <- matrix(rep(seq_len(nrank),each=B),B,nrank)
  if(nrank>1L) {
    for(j in 2L:nrank) {
      tied <- target[,j]==target[,j-1L]
      first[tied,j] <- first[tied,j-1L]
    }
    for(j in seq.int(nrank-1L,1L)) {
      tied <- target[,j]==target[,j+1L]
      last[tied,j] <- last[tied,j+1L]
    }
  }
  rank_target <- (first+last)/2
  p <- (rank_target-.5)/ncol(target)
  q5 <- function(reference) {
    nr <- ncol(reference)
    sorted <- if(nr==1L) matrix(reference,nrow=B,ncol=1L) else
      t(apply(reference,1L,sort.int,method="quick"))
    index <- as.vector(nr*p+.5)
    lo <- floor(index); hi <- ceiling(index); h <- index-lo
    rr <- rep(seq_len(B),ncol(p))
    ilo <- rr+B*(pmin(nr,pmax(1L,lo))-1L)
    ihi <- rr+B*(pmin(nr,pmax(1L,hi))-1L)
    matrix((1-h)*sorted[ilo]+h*sorted[ihi],nrow=B,ncol=ncol(p))
  }
  den <- q5(model_ref)
  if (any(den<=0)) stop("Non-positive reference quantile in multiplicative QDM.")
  as.numeric(rowMeans(target*q5(obs_ref)/den))
}

# Vectorized equivalent of lm_ratio_issue(x), with the same tolerance on
# the necessary nonnegative-population lower bounds.
focus_flow_ratio_valid <- function(x) {
  if (is.null(dim(x))) x <- matrix(x, nrow = 1L)
  x <- as.matrix(x)
  stopifnot(is.numeric(x), ncol(x) == 3L)
  answer <- rep(FALSE, nrow(x))
  i <- which(rowSums(is.finite(x)) == 3L)
  if (length(i)) {
    answer[i] <- x[i, 1L] > 0 & x[i, 1L] < 1 &
      abs(x[i, 2L]) < 1 & x[i, 3L] < 1 &
      x[i, 2L] >= 2 * x[i, 1L] - 1 - 1e-12 &
      x[i, 3L] >= (5 * x[i, 2L]^2 - 1) / 4 - 1e-12
  }
  answer
}


# Retain an interrupted staging folder without publishing incomplete results.
# The main driver calls this from on.exit if the staging folder remains.
# This preserves completed calculations; it does not assert that a saved file is
# complete and does not restart calculations or change any published result.
focus_preserve_interrupted_run <- function(stage, planned_output, results_root=NULL) {
  if(!dir.exists(stage))return(invisible(NULL))
  original_stage <- normalizePath(stage,mustWork=TRUE)
  archive_parent <- if(!is.null(results_root)) {
    file.path(results_root,"Old","Interrupted")
  } else {
    file.path(dirname(planned_output),"Old","Interrupted")
  }
  name <- basename(planned_output)
  if(!length(name) || !nzchar(name) || name %in% c(".",".."))
    name <- paste0("Results_",format(Sys.time(),"%Y%m%d_%H%M%S"))
  retained <- original_stage
  tryCatch({
    if(!dir.exists(archive_parent) &&
       !dir.create(archive_parent,recursive=TRUE,showWarnings=FALSE))
      stop("Cannot create the interrupted-run archive.")
    destination <- file.path(archive_parent,name)
    suffix <- 0L
    while(file.exists(destination)) {
      suffix <- suffix+1L
      destination <- file.path(archive_parent,sprintf("%s_interrupted_%03d",name,suffix))
    }
    if(!file.rename(original_stage,destination))
      stop("Cannot move the interrupted staging directory.")
    retained <- normalizePath(destination,mustWork=TRUE)
  },error=function(e) {
    message("Could not relocate interrupted outputs: ",conditionMessage(e),
            "\nThe original staging directory has been retained.")
  })
  # Recording the inventory must never mask the calculation error or delete data.
  tryCatch({
    paths <- list.files(retained,recursive=TRUE,full.names=TRUE,all.files=TRUE,
                        no..=TRUE)
    paths <- paths[!dir.exists(paths)]
    info <- file.info(paths)
    manifest <- data.frame(
      File=substring(paths,nchar(retained)+2L),
      Bytes=as.numeric(info$size),
      ModifiedUTC=format(info$mtime,tz="UTC",usetz=TRUE),
      stringsAsFactors=FALSE)
    manifest_path <- file.path(retained,"Interrupted_output_manifest.csv")
    note_path <- file.path(retained,"Interrupted_run.txt")
    # Preserve any previous inventory when the same retained folder is handled again.
    unique_note <- function(path) {
      if(!file.exists(path))return(path)
      i <- 1L
      while(file.exists(paste0(path,".",i)))i <- i+1L
      paste0(path,".",i)
    }
    utils::write.csv(manifest,unique_note(manifest_path),row.names=FALSE,na="")
    cached <- file.path(retained,"Tables","Rolling_flow",c(
      "Rolling_flow_estimates.csv","Rolling_flow_reference.csv",
      "Rolling_flow_point_fits.csv","Rolling_flow_bootstrap_draws.rds"))
    writeLines(c(
      "Status: interrupted before successful publication; this is not a completed results run.",
      paste0("Planned output: ",planned_output),
      paste0("Original staging path: ",original_stage),
      paste0("Retained output: ",retained),
      paste0("Saved at: ",format(Sys.time(),tz="UTC",usetz=TRUE)),
      "Existing published results were not replaced by this preservation step.",
      "The inventory records files present at interruption; it does not certify that every file is complete.",
      paste0("Saved rolling-flow estimates/reference/fits/bootstrap draws present: ",
             paste(ifelse(file.exists(cached),"yes","no"),collapse=", ")),
      "Keep these files for recovery. Do not rerun expensive calculations solely to regenerate figures."
    ),unique_note(note_path))
  },error=function(e)message("Partial outputs are retained, but their inventory could not be written: ",
                            conditionMessage(e)))
  message("Interrupted outputs preserved in: ",retained)
  invisible(retained)
}

# Main driver integration (replace the unconditional unlink on.exit):
# on.exit(focus_preserve_interrupted_run(stage,output_dir,results_root),add=TRUE)
#
# Append-runner integration (replace its current on.exit block):
# on.exit({
#   if(published)unlink(stage,recursive=TRUE)
#   else env$focus_preserve_interrupted_run(stage,run,results_root)
# },add=TRUE)
#
# Both calls leave the normal publication path unchanged. Successful main runs
# have already moved stage, and successful append runs remove only the emptied
# private staging folder. Failed calculations retain partial outputs even when
# their numerical checks or PDF validation have not yet finished.


# Rolling ensemble shortfall probabilities and fitted flow quantiles.
# The two cases share the identical changing ensemble L1 in every point and draw.
# lmomco fits remain unrestricted in discharge support.
focus_flow_settings <- function(B=NULL,seed=NULL,cores=NULL) {
  integer_setting <- function(value,env,default,minimum) {
    if(is.null(value))value <- Sys.getenv(env,unset=as.character(default))
    x <- suppressWarnings(as.numeric(value))
    if(length(x)!=1L || !is.finite(x) || x!=floor(x) || x<minimum ||
       x>.Machine$integer.max-1000000L)
      stop("Invalid ",env,": expected an integer >= ",minimum,".")
    as.integer(x)
  }
  list(B=goat_production_resamples(if(is.null(B))Sys.getenv("GOAT_FLOW_BOOTSTRAPS",unset=as.character(GOAT_RESAMPLES))else B,
       "GOAT_FLOW_BOOTSTRAPS"),
       seed=integer_setting(seed,"GOAT_FLOW_SEED",20261209L,1L),
       cores=integer_setting(cores,"GOAT_FLOW_CORES",2L,1L),
       confidence=.95,min_valid_fraction=.95,min_valid_draws=400L)
}

focus_flow_cov_row <- function(S) {
  matrix(c(S[1,1],S[1,2],S[1,3],S[2,2],S[2,3],S[3,3]),nrow=1L,
         dimnames=list(NULL,c("Cov22","Cov23","Cov24","Cov33","Cov34","Cov44")))
}

# A unit-mean fit can be rescaled without changing its family or ratios.
# This saves repeated fitting of the fixed historical shape. No flow is clipped.
focus_flow_unit_fits <- function(tau,family,allowed=NULL) {
  tau <- as.matrix(tau)
  stopifnot(ncol(tau)==3L,length(family)==nrow(tau))
  n <- nrow(tau)
  if(is.null(allowed))allowed <- rep(TRUE,n)
  stopifnot(length(allowed)==n)
  ok <- !is.na(allowed) & allowed & focus_flow_ratio_valid(tau) &
    !is.na(family) & family %in% names(goat$FIT_FUNCTIONS)
  objects <- vector("list",n)
  q <- matrix(NA_real_,n,3L,dimnames=list(NULL,c("Q05","Q50","Q95")))
  pars <- matrix(NA_real_,n,3L,dimnames=list(NULL,c("Location","Scale","Shape")))
  issue <- ifelse(ok,"","Invalid target ratios or undefined selected family")
  estimators <- lapply(names(goat$FIT_FUNCTIONS),function(f)
    getExportedValue("lmomco",paste0("qua",tolower(f))))
  names(estimators) <- names(goat$FIT_FUNCTIONS)
  for(i in which(ok)) {
    L <- stats::setNames(c(1,unname(tau[i,1L]),
                           unname(tau[i,1L]*tau[i,2L])),c("L1","L2","L3"))
    p <- goat$fit_family(L,family[i])
    if(is.null(p)) {issue[i]<-"lmomco parameter fit failed";next}
    qq <- suppressWarnings(tryCatch(estimators[[family[i]]](c(.05,.5,.95),p),
                                     error=function(e)NULL))
    if(length(qq)!=3L || any(!is.finite(qq)) || any(diff(qq)<0)) {
      issue[i] <- "Fitted quantiles undefined or unordered";next
    }
    objects[[i]] <- p
    q[i,] <- as.numeric(qq)
    pars[i,] <- unname(p$para)
    issue[i] <- ""
  }
  list(objects=objects,quantiles=q,parameters=pars,issue=issue,
       valid=!nzchar(issue),family=as.character(family))
}

focus_flow_evaluate <- function(L1,fits) {
  n <- length(L1)
  stopifnot(length(fits$objects)==n,nrow(fits$quantiles)==n)
  values <- matrix(NA_real_,n,6L,dimnames=list(NULL,
    c("P_lt_0","P_lt_2.7","P_lt_3.7","Q05","Q50","Q95")))
  pars <- fits$parameters
  pars[,1:2] <- pars[,1:2,drop=FALSE]*L1
  issue <- fits$issue
  bad_mean <- !is.finite(L1) | L1<=0
  issue[bad_mean] <- "Undefined or nonpositive ensemble L1 for unit-mean rescaling"
  cdfs <- lapply(names(goat$FIT_FUNCTIONS),function(f)
    getExportedValue("lmomco",paste0("cdf",tolower(f))))
  names(cdfs) <- names(goat$FIT_FUNCTIONS)
  for(i in which(fits$valid & !bad_mean)) {
    p <- suppressWarnings(tryCatch(cdfs[[fits$family[i]]](c(0,2.7,3.7)/L1[i],
                                                         fits$objects[[i]]),
                                     error=function(e)NULL))
    qq <- fits$quantiles[i,]*L1[i]
    if(length(p)!=3L || any(!is.finite(p)) || any(p<0|p>1) ||
       any(diff(p)<0) || any(!is.finite(qq))) {
      issue[i]<-"Fitted CDF or flow quantile evaluation failed";next
    }
    values[i,] <- c(as.numeric(p),as.numeric(qq))
    issue[i] <- ""
  }
  list(values=values,parameters=pars,issue=issue,valid=!nzchar(issue))
}





# Shared Arrow QDM helpers.
focus_arrow_qdm_values <- function(raw_target, obs_ref, model_ref) {
  focus_qdm_values(raw_target,obs_ref,model_ref,return_details=TRUE)
}

focus_arrow_qdm_reference <- function(annual) {
  annual <- annual[order(annual$Year),]
  if (anyDuplicated(annual$Year)) stop("Duplicate Arrow annual years.")
  paired <- which(is.finite(annual$Goat)&is.finite(annual$Arrow))
  if (length(paired)<8L) stop("Insufficient common seasons for Arrow QDM.")
  fitting <- head(paired,length(paired)%/%2L)
  heldout <- setdiff(paired,fitting)
  if (max(annual$Year[fitting])>=min(annual$Year[heldout]))
    stop("Arrow QDM fitting and holdout samples overlap in time.")
  list(years=annual$Year[fitting],test_years=annual$Year[heldout],
       goat=annual$Goat[fitting],arrow=annual$Arrow[fitting])
}

focus_arrow_qdm_benchmark <- function(annual,years,reference=NULL,last_goat=1994L) {
  years <- as.integer(years)
  if (!length(years) || anyDuplicated(years) || anyDuplicated(annual$Year))
    stop("A benchmark must have unique, nonempty annual keys.")
  if (is.null(reference)) reference <- focus_arrow_qdm_reference(annual)
  d <- annual[match(years,annual$Year),]
  if (anyNA(d$Year)) stop("Missing Arrow benchmark year.")
  measured <- years<=last_goat
  if (any(!is.finite(d$Goat[measured])) || any(!is.finite(d$Arrow[!measured])))
    stop("Missing measured Goat or post-gauge Arrow value in a benchmark window.")
  target <- which(is.finite(d$Arrow))
  corrected <- probability <- rep(NA_real_,length(years))
  if (length(target)) {
    q <- focus_arrow_qdm_values(d$Arrow[target],reference$goat,reference$arrow)
    corrected[target] <- q$Corrected
    probability[target] <- q$Probability
  }
  values <- ifelse(measured,d$Goat,corrected)
  if (any(!is.finite(values))) stop("Non-finite Arrow-QDM benchmark estimate.")
  annual_values <- data.frame(Year=years,MeasuredGoat=d$Goat,RawArrow=d$Arrow,
    QDMTargetProbability=probability,ArrowQDM=corrected,Benchmark=values,
    BenchmarkSource=ifelse(measured,"Measured Goat","Arrow QDM"))
  list(L1=mean(values),values=annual_values,target_years=years[target],
       target_n=length(target),measured_n=sum(measured),arrow_n=sum(!measured))
}

focus_arrow_qdm_build_tables <- function(a,history,target,last_goat=1994L) {
  a <- a[order(a$Year),]
  reference <- focus_arrow_qdm_reference(a)
  train <- match(reference$years,a$Year)
  test <- match(reference$test_years,a$Year)
  # Remove old global-regression predictions when rebuilding from an older table.
  a$ArrowRegression <- NULL
  a$FitRole <- "Outside paired split"
  a$FitRole[train] <- "Fitting"
  a$FitRole[test] <- "Held out"
  a$BenchmarkSource <- "Missing"
  measured <- is.finite(a$Goat)&a$Year<=last_goat
  extension <- which(a$Year>last_goat&is.finite(a$Arrow))
  if (!length(extension)) stop("No approved Arrow September after Goat gauge closure.")
  a$BenchmarkSource[measured] <- "Measured Goat"
  a$BenchmarkSource[extension] <- "Arrow QDM (window-specific)"
  # Annual measured observations are retained. Post-gauge corrected values are
  # exported in the period/window ledgers, never as one global annual series.
  a$Benchmark <- ifelse(measured,a$Goat,NA_real_)
  a$BenchmarkAvailable <- measured|seq_len(nrow(a))%in%extension
  str_years <- function(x) paste(x,collapse=" ")
  available_years <- a$Year[a$BenchmarkAvailable]
  endpoints <- seq.int(goat_window_size(),length(available_years))
  endpoints <- endpoints[available_years[endpoints]>=last_goat]
  ledgers <- vector("list",length(endpoints))
  windows <- lapply(seq_along(endpoints),function(j) {
    i <- endpoints[j]
    years <- available_years[seq.int(i-(goat_window_size()-1L),i)]
    z <- focus_arrow_qdm_benchmark(a,years,reference,last_goat)
    ledgers[[j]] <<- cbind(StartYear=years[1L],EndYear=tail(years,1L),z$values)
    data.frame(Series="Goat extended from Arrow Creek",Model="WSC 08NH084",
      Scenario="benchmark",Segment="Measured Goat then Arrow QDM",
      StartYear=years[1L],EndYear=tail(years,1L),N=length(years),Years=str_years(years),
      L1=z$L1,NMeasuredGoat=z$measured_n,NArrowPredicted=z$arrow_n,
      MeasuredYears=str_years(years[years<=last_goat]),
      PredictedYears=str_years(years[years>last_goat]),
      ArrowQDMTargetN=z$target_n,ArrowQDMTargetYears=str_years(z$target_years),
      QDMFitN=length(reference$years),QDMFitYears=str_years(reference$years))
  })
  b <- do.call(rbind,windows)
  stopifnot(b$EndYear[1L]==last_goat,b$NMeasuredGoat[1L]==goat_window_size(),
    abs(b$L1[1L]-mean(tail(a$Goat[measured],goat_window_size())))<1e-10,
    all(b$NMeasuredGoat+b$NArrowPredicted==goat_window_size()),
    identical(as.integer(b$EndYear[-1L]),as.integer(a$Year[extension])))
  years_in_weather <- history$Year[is.finite(history$VIC)]
  periods <- list("Arrow fitting"=train,"Arrow holdout"=test,
    "Post-1994 weather overlap"=intersect(extension,which(a$Year%in%years_in_weather)),
    "Post-1994 CMIP6 historical"=extension[a$Year[extension]<=2014L],
    "Post-1994 CMIP6 scenario"=extension[a$Year[extension]>2014L],
    "Full Arrow extension"=extension)
  period_values <- list()
  describe <- function(period,id) {
    if (!length(id)) return(NULL)
    corrected <- focus_arrow_qdm_values(a$Arrow[id],reference$goat,reference$arrow)
    bm <- focus_arrow_qdm_benchmark(a,a$Year[id],reference,last_goat)
    period_values[[period]] <<- data.frame(Period=period,Year=a$Year[id],
      RawArrow=a$Arrow[id],MeasuredGoat=a$Goat[id],corrected,
      Benchmark=bm$values$Benchmark,BenchmarkSource=bm$values$BenchmarkSource)
    data.frame(Period=period,First=min(a$Year[id]),Last=max(a$Year[id]),N=length(id),
      Years=str_years(a$Year[id]),ArrowQDML1=mean(corrected$Corrected),
      RawArrowL1=mean(a$Arrow[id]),MeasuredGoatL1=if(all(is.finite(a$Goat[id])))mean(a$Goat[id])else NA_real_,
      BenchmarkL1=bm$L1,StationaryTrainingGoatL1=mean(reference$goat))
  }
  period_scores <- do.call(rbind,Map(describe,names(periods),periods))
  calibration <- data.frame(Method="Multiplicative QDM",FittingSeasons=length(train),
    FitFrom=min(a$Year[train]),FitTo=max(a$Year[train]),FittingYears=str_years(a$Year[train]),
    HoldoutSeasons=length(test),HoldoutYears=str_years(a$Year[test]),
    TrainingGoatL1=mean(reference$goat),TrainingArrowL1=mean(reference$arrow),
    QuantileType=5L,TargetRanks="Average rank minus 0.5 divided by target N",
    GoatGauge="08NH004",ArrowGauge="08NH084")
  files <- list(Arrow_extension_annual=a,Arrow_extension_calibration=calibration,
    Arrow_extension_periods=period_scores,Arrow_extension_calibration_window_L1=b,
    Arrow_QDM_rolling_window_values=do.call(rbind,ledgers),
    Arrow_QDM_period_values=do.call(rbind,period_values))
  dir.create(target,recursive=TRUE,showWarnings=FALSE)
  for (nm in names(files)) utils::write.csv(files[[nm]],file.path(target,paste0(nm,".csv")),
                                           row.names=FALSE,na="")
  writeLines(c("Arrow-to-Goat correction: multiplicative QDM followed by a period/window mean.",
    "Calibration uses the chronological first half of all complete matched measured-Goat/Arrow seasons; the later half is held out.",
    "Reference quantiles use R type 5. Target probabilities use average ranks (rank - 0.5)/N.",
    "There is no subsequent correction of L1 and no global corrected annual Arrow series.",
    "A rolling benchmark keeps measured Goat values through 1994, and uses corrected Arrow estimates for later seasons.",
    "For each selected benchmark window, its QDM target comprises every available Arrow value on that exact window's selected years. The exported target count can be below 40 when earlier Arrow data are missing.",
    "Post-gauge comparisons recompute both Arrow and model QDM on the exact compared period, with their own frozen observed/source calibration samples.",
    "Arrow is a proxy after gauge closure, not an independent measured-Goat validation record."),
    file.path(target,"Arrow_QDM_methods.txt"))
  b
}


# Shared multiplicative QDM for annual low-flow samples.
# The retained mean correction uses QDM followed by the target-period mean.

focus_qdm_values <- function(target, observed_reference, model_reference,
                             return_details=FALSE) {
  vectors <- list(target,observed_reference,model_reference)
  if(any(!vapply(vectors,function(x)is.numeric(x)&&length(x)>0L&&all(is.finite(x)),logical(1L))))
    stop("QDM needs nonempty finite target, observed-reference and source-reference samples.")
  p <- (rank(target,ties.method="average")-.5)/length(target)
  oq <- as.numeric(stats::quantile(observed_reference,p,type=5,names=FALSE))
  mq <- as.numeric(stats::quantile(model_reference,p,type=5,names=FALSE))
  if(any(mq<=0))stop("Multiplicative QDM is undefined for a non-positive source-reference quantile; no floor was applied.")
  corrected <- as.numeric(target)*oq/mq
  if(any(!is.finite(corrected)))stop("Nonfinite QDM-corrected annual value.")
  if(isTRUE(return_details))return(data.frame(Raw=as.numeric(target),Probability=p,
    ObservedReference=oq,ModelReference=mq,Corrected=corrected))
  corrected
}

# ============================================================================
# PRODUCTION PROJECTIONS: independent of the historical blocked validation.
# All models start from the final calibration-sized approved Goat window.
# ============================================================================
# ============================================================================
# Anchored ensemble projections and covariance auditing
# ============================================================================
anchor_ratio_names <- c("LCV","Lskewness","Lkurtosis")
anchor_lmom <- function(x) {
  x <- as.matrix(x); n <- ncol(x)
  if(n<4L || any(!is.finite(x))) stop("Invalid annual L-moment sample")
  rank0 <- seq_len(n)-1L
  b <- vapply(0:3,function(k) choose(rank0,k)/(n*choose(n-1L,k)),numeric(n))
  w <- cbind(b[,1],2*b[,2]-b[,1],6*b[,3]-6*b[,2]+b[,1],20*b[,4]-30*b[,3]+12*b[,2]-b[,1])
  z <- t(apply(x,1L,sort.int,method="quick")) %*% w
  r <- cbind(z[,2]/z[,1],z[,3]/z[,2],z[,4]/z[,2]); colnames(r)<-anchor_ratio_names
  r[!is.finite(r)] <- NA_real_
  list(L1=z[,1],tau=r)
}
anchor_september <- function(root,id) {
  d <- utils::read.csv(file.path(root,"Fresh_Observations",paste0("daily_",id,".csv")),stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(d$Date))
  good <- d$Status=="Approved" & substr(d$Date,6,7)=="09" & is.finite(d$Flow)
  if("Source"%in%names(d)) good <- good & d$Source=="Historical"
  d<-d[which(good),]; d<-d[order(d$Date),]
  annual<-lapply(split(d,substr(d$Date,1,4)),function(z){
    if(!identical(substr(z$Date,9,10),sprintf("%02d",1:30)) || any(z$Flow<0))return(NULL)
    m<-vapply(c(1L,5L,7L),function(k)min(vapply(seq_len(31L-k),function(j)mean(z$Flow[j:(j+k-1L)]),numeric(1))),numeric(1))
    data.frame(Year=as.integer(substr(z$Date[1],1,4)),Min1=m[1],Min5=m[2],Min7=m[3])
  })
  a<-do.call(rbind,annual); a[order(a$Year),,drop=FALSE]
}

anchor_early_duration_coefficients <- function(root,validation,inputs) {
  if(!exists("fits",goat_tau_state,inherits=FALSE) ||
     !all(c("1","5","7")%in%names(goat_tau_state$fits)))
    stop("Regularized duration calibration must be initialized before coefficient export.")
  out <- do.call(rbind,lapply(c(1L,5L,7L),function(day) {
    fit <- goat_tau_state$fits[[as.character(day)]]
    data.frame(Days=day,Ratio=goat_tau_ratio_names,Multiplier=as.numeric(fit$beta),
      N=fit$ntrain,First=min(fit$train_years),Last=max(fit$train_years),
      TrainingYears=paste(fit$train_years,collapse=" "),
      SelectionN=fit$ntest,SelectionYears=paste(fit$test_years,collapse=" "),
      TrainGoat=as.numeric(fit$point$q_train),TrainPrecip=as.numeric(fit$point$p_train),
      PrecipVariance=as.numeric(fit$point$train_p_variance),Lambda=fit$settings$lambda,
      SelectedBootstrap=fit$point$selected_index,SelectionDistance=fit$point$distance,
      CoefficientMethod="Regularized, joint bootstrap minimum Mahalanobis",
      IndependentValidation=FALSE)
  }))
  dir.create(file.path(validation,"Duration"),recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(out,file.path(validation,"Duration","Duration_shape_coefficients.csv"),
    row.names=FALSE,na="")
  invisible(out)
}

anchor_inputs <- function(root,validation,inputs,expected_models=goat_main_models(),width=goat_window_size()) {
  stopifnot(length(width)==1L,is.finite(width),width==as.integer(width),width>=4L)
  goat_assert_members(inputs$annual,expected_models)
  obs<-anchor_september(root,"08NH004"); arr<-anchor_september(root,"08NH084")
  if(nrow(obs)<width)stop("Fewer than ",width," complete approved Goat seasons")
  years<-tail(obs$Year,width); end<-max(years)
  hyd<-utils::read.csv(file.path(validation,"Observed","Annual_observed_and_weather_driven_minima.csv"))
  pnw<-utils::read.csv(file.path(validation,"Ellipsoids","PNWNAmet_AugSep.csv"))
  st<-focus_station_years(root); st<-st[which(st$CommonComplete & is.finite(st$Value)),]
  source<-function(id,model,scenario,kind,fy,f,py,p){
    ff<-is.finite(f)&f>=0; pp<-is.finite(p)&p>=0
    stopifnot(!anyDuplicated(fy),!anyDuplicated(py))
    list(Series=id,Model=model,Scenario=scenario,Source=kind,
      flow=setNames(as.numeric(f[ff]),fy[ff]),precip=setNames(as.numeric(p[pp]),py[pp]))
  }
  sources<-c(list(Arrow=source("Arrow + Creston","Arrow Creek","station","Arrow",arr$Year,arr$Min5,st$Year,st$Value),
    Weather=source("PNWNAmet VIC","PNWNAmet","weather","Weather",hyd$Year,hyd$VIC,pnw$Year,pnw$Value)),
    lapply(split(inputs$annual,inputs$annual$Series),function(d)source(as.character(d$Series[1]),as.character(d$Model[1]),as.character(d$Scenario[1]),"GCM",d$Year,d$RawVIC,d$Year,d$AugSep_mm)))
  yy<-function(v)as.integer(names(v))
  sources<-lapply(sources,function(s){
    s$fy<-sort(intersect(years,yy(s$flow))); s$py<-sort(intersect(years,yy(s$precip)))
    if(length(s$fy)<4L || length(s$py)<4L)stop("Insufficient projection calibration overlap: ",s$Series)
    s$future_f<-sort(yy(s$flow)[yy(s$flow)>end]); s$future_p<-sort(yy(s$precip)[yy(s$precip)>end])
    s$ends<-c(end,intersect(s$future_f,s$future_p))
    s
  })
  stopifnot(sum(vapply(sources,function(s)s$Source=="GCM",logical(1)))==2L*length(expected_models))
  # Audit historical SSP discrepancies; never splice or silently average them.
  checks<-list()
  for(m in unique(vapply(sources,function(s)s$Model,character(1)))) {
    a<-Filter(function(s)s$Model==m && s$Scenario=="ssp245",sources)
    b<-Filter(function(s)s$Model==m && s$Scenario=="ssp585",sources)
    if(length(a)==1L && length(b)==1L)for(k in c("flow","precip")){
      aa<-a[[1]][[k]];bb<-b[[1]][[k]]; y<-intersect(names(aa),names(bb));y<-y[as.integer(y)<=2014L]
      delta<-if(length(y))max(abs(aa[y]-bb[y]))else NA_real_
      checks[[length(checks)+1L]]<-data.frame(Model=m,Variable=k,N=length(y),MaxHistoricalDifference=delta,Identical=is.finite(delta)&&delta==0)
      if(!is.finite(delta)||delta>1e-10)warning("Historical SSP source discrepancy: ",m," ",k,". Retaining original inputs.",call.=FALSE)
    }
  }
  list(obs=obs,years=years,end=end,width=width,sources=sources,history_checks=do.call(rbind,checks))
}
anchor_years <- function(y) paste(as.integer(y),collapse=" ")
anchor_get <- function(v,y) { x<-as.numeric(v[as.character(y)]);if(any(!is.finite(x)))stop("Missing source season in explicit ledger");x }
anchor_window <- function(reference,future,end,width=goat_window_size()) tail(c(reference,future[future<=end]),width)
# Joint nonparametric bootstrap conditional on sample sizes and observed year
# availability: identical ledgers share draws; shared-year strata are sampled
# once and reused. A different endpoint is a separate pointwise experiment.
anchor_draw_ledgers <- function(ledgers,B,seed) {
  keys<-vapply(ledgers,anchor_years,character(1)); unique_ledgers<-ledgers[!duplicated(keys)]; uk<-unique(keys)
  years<-sort(unique(unlist(unique_ledgers,use.names=FALSE)))
  membership<-vapply(unique_ledgers,function(y)years%in%y,logical(length(years)))
  if(is.null(dim(membership))) membership<-matrix(membership,ncol=1L)
  strata<-split(years,apply(membership,1L,paste0,collapse=""))
  set.seed(seed)
  res<-lapply(strata,function(y)matrix(y[sample.int(length(y),length(y)*B,replace=TRUE)],nrow=B,byrow=TRUE))
  indices<-lapply(unique_ledgers,function(y){
    include<-vapply(strata,function(s)all(s%in%y),logical(1)); z<-do.call(cbind,res[include]);
    stopifnot(ncol(z)==length(y)); rbind(y,z)
  })
  names(indices)<-uk; setNames(lapply(keys,function(key)indices[[key]]),names(ledgers))
}
# Row 1 is the central estimate; subsequent rows are aligned bootstrap draws.
# All empirical ratio covariance calculations condition on complete admissible
# triplets. An optional additional mask imposes shared regional eligibility.
anchor_cov <- function(tau, allowed = NULL) {
  tau <- as.matrix(tau)
  stopifnot(is.numeric(tau), ncol(tau) == 3L, nrow(tau) >= 1L)
  if (is.null(allowed)) allowed <- rep(TRUE, nrow(tau))
  stopifnot(length(allowed) == nrow(tau))
  good <- !is.na(allowed) & as.logical(allowed) & focus_flow_ratio_valid(tau)
  good[1L] <- FALSE
  goat_tau_cov(tau, good)
}

# Test the dimensions that will actually be used. No jitter, eigenvalue floor,
# generalized inverse, or replacement covariance is introduced.
anchor_covariance_pd <- function(S, dims = seq_len(nrow(S))) {
  if (!is.matrix(S) || !is.numeric(S) || nrow(S) != ncol(S)) return(FALSE)
  if (!length(dims) || anyNA(dims) || any(dims != as.integer(dims)) ||
      any(dims < 1L | dims > nrow(S)) || anyDuplicated(dims)) return(FALSE)
  C <- S[dims, dims, drop = FALSE]
  if (any(!is.finite(C))) return(FALSE)
  scale <- max(abs(C))
  if (!is.finite(scale) || scale <= 0 ||
      max(abs(C - t(C))) > 1e-10 * scale) return(FALSE)
  !inherits(try(chol((C + t(C)) / 2), silent = TRUE), "try-error")
}

anchor_covariance_entries <- function(S, prefix = "") {
  stopifnot(is.matrix(S), identical(dim(S), c(3L, 3L)))
  stats::setNames(c(S[1L, 1L], S[1L, 2L], S[1L, 3L],
                   S[2L, 2L], S[2L, 3L], S[3L, 3L]),
                  paste0(prefix, c("Cov22", "Cov23", "Cov24",
                                   "Cov33", "Cov34", "Cov44")))
}

# Preserve the analytical empirical-bootstrap/delta covariance at the observed
# anchor. At other endpoints, sample covariance uses only admissible triplets
# satisfying the applicable member or common regional eligibility mask.
anchor_covariance_state <- function(meta, duration, tau, allowed,
                                    observed, at_anchor, base_cov) {
  tau <- as.matrix(tau)
  stopifnot(is.data.frame(meta), nrow(meta) == 1L, is.numeric(tau),
            ncol(tau) == 3L, nrow(tau) >= 1L,
            length(allowed) == nrow(tau),
            length(observed) == 1L, !is.na(observed),
            length(at_anchor) == 1L, !is.na(at_anchor))
  finite <- rowSums(is.finite(tau)) == 3L
  eligible <- finite & !is.na(allowed) & as.logical(allowed) &
    focus_flow_ratio_valid(tau)
  finite[1L] <- eligible[1L] <- FALSE
  if (isTRUE(at_anchor)) {
    stopifnot(is.matrix(base_cov), identical(dim(base_cov), c(3L, 3L)))
    S <- base_cov
    method <- "Observed_anchor_exact_bootstrap_delta"
    used_draws <- NA_integer_
  } else {
    S <- anchor_cov(tau, eligible)
    method <- if (isTRUE(observed)) "Observed_admissible_bootstrap" else "Projected_admissible_bootstrap"
    used_draws <- sum(eligible)
  }
  requested <- nrow(tau) - 1L
  audit <- cbind(meta, data.frame(
    Days = as.integer(duration), CovarianceMethod = method,
    RequestedDraws = requested, FiniteDraws = sum(finite),
    AdmissibleDraws = sum(eligible), NonfiniteDraws = requested - sum(finite),
    InvalidFiniteDraws = sum(finite & !eligible),
    RejectedDraws = requested - sum(eligible), UsedDraws = used_draws,
    AdmissibleFraction = if (requested > 0L) sum(eligible) / requested else NA_real_,
    Full3DPositiveDefinite = anchor_covariance_pd(S),
    Metric2DPositiveDefinite = anchor_covariance_pd(S, 2:3),
    stringsAsFactors = FALSE),
    as.data.frame(as.list(anchor_covariance_entries(S)), optional = TRUE))
  rownames(audit) <- NULL
  list(S = S, audit = audit)
}

# Check the regional covariance two ways, using one complete-case row mask for
# every diagonal and cross-member block. Standalone member covariances can have
# different eligibility masks and must not be substituted into this identity.
# All nine entries of each i,j cross block are retained: C_ij need not be
# symmetric, whereas C_ji = t(C_ij).
anchor_regional_covariance_audit <- function(member_tau, weights, regional_tau,
                                             common_allowed, meta, duration) {
  stopifnot(is.list(member_tau), length(member_tau) > 0L,
            !is.null(names(member_tau)), !anyNA(names(member_tau)),
            all(nzchar(names(member_tau))), !anyDuplicated(names(member_tau)),
            is.data.frame(meta), nrow(meta) == 1L)
  ids <- names(member_tau)
  M <- length(member_tau)
  member_tau <- lapply(member_tau, as.matrix)
  n <- nrow(member_tau[[1L]])
  stopifnot(n >= 1L, all(vapply(member_tau, function(x)
    is.numeric(x) && identical(dim(x), c(n, 3L)), logical(1L))))
  stopifnot(is.numeric(weights), length(weights) == M,
            all(is.finite(weights)), all(weights >= 0),
            abs(sum(weights) - 1) <= 1e-12)
  if (!is.null(names(weights))) {
    stopifnot(!anyDuplicated(names(weights)), setequal(names(weights), ids))
    weights <- weights[ids]
  }
  weights <- as.numeric(weights)
  regional_tau <- as.matrix(regional_tau)
  stopifnot(is.numeric(regional_tau), identical(dim(regional_tau), c(n, 3L)),
            length(common_allowed) == n)
  X <- do.call(cbind, member_tau)
  weighted_means <- Reduce(`+`, Map(function(x, w) x * w, member_tau, weights))
  finite <- rowSums(is.finite(X)) == ncol(X) &
    rowSums(is.finite(regional_tau)) == 3L &
    rowSums(is.finite(weighted_means)) == 3L
  finite[1L] <- FALSE
  member_admissible <- Reduce(`&`, lapply(member_tau, focus_flow_ratio_valid)) &
    focus_flow_ratio_valid(regional_tau)
  if (any(!is.na(common_allowed) & as.logical(common_allowed) & !member_admissible))
    stop("Regional admissibility must require every retained member; invalid members cannot cancel in an average.")
  admissible <- finite & member_admissible & !is.na(common_allowed) & as.logical(common_allowed)
  A <- kronecker(matrix(weights, nrow = 1L), diag(3L))
  missing <- matrix(NA_real_, 3L, 3L)
  block_names <- paste0("Cov", rep(2:4, each = 3L), rep(2:4, times = 3L))
  keep <- admissible
  count <- sum(keep)
  within <- cross <- direct <- reconstructed <- missing
  Omega <- NULL
  maximum_error <- relative_error <- mean_error <- assembly_error <- NA_real_
  identity_pass <- mean_pass <- NA
  status <- "Insufficient_common_draws"
  if (count >= 4L) {
    Omega <- stats::cov(X[keep, , drop = FALSE])
    direct <- stats::cov(regional_tau[keep, , drop = FALSE])
    reconstructed <- A %*% Omega %*% t(A)
    within <- cross <- matrix(0, 3L, 3L)
    for (i in seq_len(M)) {
      ii <- (3L * (i - 1L) + 1L):(3L * i)
      within <- within + weights[i]^2 * Omega[ii, ii, drop = FALSE]
      if (i < M) for (j in seq.int(i + 1L, M)) {
        jj <- (3L * (j - 1L) + 1L):(3L * j)
        Cij <- Omega[ii, jj, drop = FALSE]
        cross <- cross + weights[i] * weights[j] * (Cij + t(Cij))
      }
    }
    if (all(is.finite(Omega)) && all(is.finite(direct)) &&
        all(is.finite(reconstructed))) {
      mean_error <- max(abs(weighted_means[keep, , drop = FALSE] -
                            regional_tau[keep, , drop = FALSE]))
      mean_scale <- max(1, abs(weighted_means[keep, , drop = FALSE]),
                        abs(regional_tau[keep, , drop = FALSE]))
      mean_pass <- mean_error <= 1e-10 * mean_scale
      assembly_error <- max(abs(within + cross - reconstructed))
      maximum_error <- max(abs(reconstructed - direct), assembly_error)
      # Include the component scale so harmless rounding under cancellation
      # is not mistaken for an identity failure when the mean has tiny variance.
      covariance_scale <- max(abs(direct), abs(reconstructed), abs(within),
                              abs(cross), .Machine$double.eps)
      relative_error <- maximum_error / covariance_scale
      identity_pass <- relative_error <= 1e-10
      if (!isTRUE(mean_pass) || !isTRUE(identity_pass))
        stop("Regional covariance identity failed on common admissible draws",
             ": aligned member draws, weights or regional averages are inconsistent.")
      status <- "Verified"
    } else {
      status <- "Nonfinite_covariance"
    }
  }
  checks <- cbind(meta, data.frame(
    Days = as.integer(duration), CovarianceScope = "Common_admissible",
    Members = M, RequestedDraws = n - 1L, Draws = count,
    ExcludedDraws = n - 1L - count, WeightSum = sum(weights),
    Status = status, CovarianceIdentityPass = identity_pass,
    RegionalMeanPass = mean_pass, MaxAbsError = maximum_error,
    RelativeError = relative_error, MeanMaxAbsError = mean_error,
    AssemblyMaxAbsError = assembly_error,
    Full3DPositiveDefinite = anchor_covariance_pd(direct),
    Metric2DPositiveDefinite = anchor_covariance_pd(direct, 2:3),
    stringsAsFactors = FALSE),
    as.data.frame(as.list(c(anchor_covariance_entries(within, "Within"),
                            anchor_covariance_entries(cross, "Cross"),
                            anchor_covariance_entries(direct, "Regional"))),
                  optional = TRUE))
  pairs <- list()
  for (i in seq_len(M)) for (j in seq.int(i, M)) {
    Cij <- missing
    if (!is.null(Omega)) {
      ii <- (3L * (i - 1L) + 1L):(3L * i)
      jj <- (3L * (j - 1L) + 1L):(3L * j)
      Cij <- Omega[ii, jj, drop = FALSE]
    }
    fields <- stats::setNames(as.numeric(t(Cij)), block_names)
    pairs[[length(pairs) + 1L]] <- cbind(meta, data.frame(
      Days = as.integer(duration), CovarianceScope = "Common_admissible",
      MemberI = ids[i], MemberJ = ids[j],
      WeightI = weights[i], WeightJ = weights[j],
      PairWeight = weights[i] * weights[j],
      Draws = count, Status = status, stringsAsFactors = FALSE),
      as.data.frame(as.list(fields), optional = TRUE))
  }
  blocks <- do.call(rbind, pairs)
  rownames(checks) <- rownames(blocks) <- NULL
  list(checks = checks, blocks = blocks)
}

# Exact nearest theoretical grid point in the profiled Mahalanobis metric.
# RANN is optional acceleration; fallback is the original grid implementation.
anchor_select <- function(tau,S,nodes,allow=rep(TRUE,nrow(tau)),all_distances=FALSE) {
  stopifnot(is.matrix(tau),ncol(tau)==3L,is.matrix(S),all(dim(S)==c(3L,3L)),length(allow)==nrow(tau))
  n<-nrow(tau); out<-rep(NA_character_,n); d<-rep(NA_real_,n); ties<-rep(NA_character_,n)
  ds<-setNames(rep(NA_real_,length(nodes)),names(nodes))
  valid<-which(!is.na(allow) & allow & focus_flow_ratio_valid(tau))
  # The unrestricted L-CV coordinate is profiled out. Its singularity must not
  # veto a defined skewness/kurtosis metric; full 3D validity is audited separately.
  if(!length(valid)||!anchor_covariance_pd(S,c(2L,3L)))return(list(family=out,D=d,ties=ties,distances=ds))
  C<-chol(S[2:3,2:3]); whiten<-function(z) z%*%solve(C)
  # For row vectors v, v %*% solve(C) has norm squared v S^-1 v'.
  # Search each family separately for exact family-order ties and distances.
  q<-whiten(tau[valid,2:3,drop=FALSE]); dd<-matrix(NA_real_,length(valid),length(nodes))
  for(j in seq_along(nodes)){
    p<-whiten(nodes[[j]]$v)
    if(requireNamespace("RANN",quietly=TRUE)) dd[,j]<-RANN::nn2(p,q,k=1L,eps=0)$nn.dists[,1]
    else dd[,j]<-vapply(seq_len(nrow(q)),function(i)sqrt(min(rowSums(sweep(p,2,q[i,],"-")^2))),numeric(1))
  }
  best<-max.col(-dd,ties.method="first"); out[valid]<-names(nodes)[best]; d[valid]<-dd[cbind(seq_along(valid),best)]
  ties[valid]<-vapply(seq_along(valid),function(i)paste(names(nodes)[dd[i,]==min(dd[i,])],collapse="; "),character(1))
  if(1L%in%valid)ds[]<-dd[match(1L,valid),]
  list(family=out,D=d,ties=ties,distances=ds)
}
anchor_quantiles <- function(x,settings) {
  v<-x[-1L]; v<-v[is.finite(v)]; n<-length(v)
  q<-if(n>=2L)as.numeric(stats::quantile(v,c(.025,.975),type=7,names=FALSE))else c(NA_real_,NA_real_)
  c(Estimate=unname(x[1]),Lower95=q[1],Upper95=q[2],ValidDraws=n,RequestedDraws=settings$B,
    BandAvailable=as.integer(is.finite(x[1])&&n>=settings$min_valid_draws),HighSuccess=as.integer(n/settings$B>=.95))
}
anchor_meta <- function(s,end,fy,py,ref_f,ref_p,anchor_end) data.frame(Series=s$Series,Model=s$Model,Scenario=s$Scenario,Source=s$Source,
  EndYear=end,AnchorYear=anchor_end,FlowStart=min(fy),FlowN=length(fy),FlowYears=anchor_years(fy),
  PrecipStart=if(length(py))min(py)else NA_integer_,PrecipN=length(py),PrecipYears=anchor_years(py),
  QDMFitN=length(ref_f),QDMFitYears=anchor_years(ref_f),PrecipFitN=length(ref_p),PrecipFitYears=anchor_years(ref_p),stringsAsFactors=FALSE)
anchor_duration_summary <- function(meta,duration,tau,S,sel,allowed,settings){
  ok<-allowed & focus_flow_ratio_valid(tau)
  vals<-tau; vals[!ok,]<-NA_real_
  lim<-lapply(seq_len(3L),function(j)anchor_quantiles(vals[,j],settings))
  ci<-unlist(lapply(seq_len(3L),function(j)setNames(lim[[j]][c("Lower95","Upper95","ValidDraws")],paste0(anchor_ratio_names[j],c("Lower95","Upper95","ValidDraws")))),use.names=TRUE)
  f<-table(factor(sel$family[-1L],levels=names(goat$FIT_FUNCTIONS)))
  freq<-setNames(as.numeric(f)/settings$B,paste0("SelectionFrequency_",names(f)))
  cbind(meta,Days=duration,Family=sel$family[1],Distance=sel$D[1],LCV=tau[1,1],Lskewness=tau[1,2],Lkurtosis=tau[1,3],
    focus_flow_cov_row(S),ValidDraws=sum(!is.na(sel$family[-1L])),as.data.frame(as.list(c(ci,freq))))
}
anchor_fitted_parameter_values <- function(parameters,family,valid) {
  parameters<-as.matrix(parameters)
  stopifnot(ncol(parameters)==3L,length(family)==nrow(parameters),length(valid)==nrow(parameters))
  same<-!is.na(family) & !is.na(family[1L]) & family==family[1L] & !is.na(valid) & valid
  same[is.na(same)]<-FALSE
  parameters[!same,]<-NA_real_
  parameters
}
anchor_summarize <- function(meta,L1,tau,base,nodes,settings,at_anchor=FALSE,observed=FALSE,allowed=NULL,base_cov=NULL,duration=5L,fixed_fits=NULL) {
  n<-length(L1); stopifnot(nrow(tau)==n,nrow(base)==n)
  if(is.null(allowed))allowed<-rep(TRUE,n)
  covariance<-anchor_covariance_state(meta,duration,tau,allowed,observed,at_anchor,base_cov)
  S<-covariance$S
  # Keep the analytical observed-anchor metric. All other bootstrap ratio
  # metrics condition on admissibility, before distribution fit failures.
  # This is covariance-weighted ranking; no nominal family acceptance test is added.
  changed<-anchor_select(tau,S,nodes,allowed)
  if(duration!=5L){
    return(list(duration=anchor_duration_summary(meta,duration,tau,S,changed,allowed,settings),covariance=covariance$audit))
  }
  base_sel<-if(observed)changed else anchor_select(base[1,,drop=FALSE],base_cov,nodes)
  # At the common anchor both cases have the same centre, covariance, selection
  # and bootstrap outcomes. Fixed family is held at the anchor point family.
  fixed_family<-rep(base_sel$family[1],n)
  if(at_anchor&&!observed){changed<-list(family=fixed_family,D=rep(base_sel$D[1],n),ties=rep(base_sel$ties[1],n),distances=base_sel$distances)}
  if(observed && at_anchor)changed$family<-rep(changed$family[1],n)
  cases<-if(observed)list(Observed=list(tau=tau,sel=changed,allowed=allowed))else
    list(Fixed=list(tau=base,sel=list(family=fixed_family,D=rep(base_sel$D[1],n),ties=rep(base_sel$ties[1],n)),allowed=rep(TRUE,n)),
         Changing=list(tau=tau,sel=changed,allowed=allowed))
  rows<-list(); freqs<-list(); fits_meta<-list(); paired_values<-list()
  for(case in names(cases)){
    a<-cases[[case]]; family<-a$sel$family
    fits<-if(case=="Fixed"&&!is.null(fixed_fits))fixed_fits else focus_flow_unit_fits(a$tau,family,a$allowed)
    out<-focus_flow_evaluate(L1,fits)
    # Parameter meanings differ by family. Their intervals condition on
    # the point-selected family; probabilities and quantiles retain all valid families.
    fitted_params<-anchor_fitted_parameter_values(out$parameters,family,out$valid)
    v<-cbind(L1=L1,a$tau,fitted_params,out$values)
    ratio_ok<-a$allowed & focus_flow_ratio_valid(a$tau)
    # Raw target centres and covariance remain in the region audit. Production
    # plots and bands use only admissible population targets, not clipped values.
    v[!ratio_ok,anchor_ratio_names]<-NA_real_
    paired_values[[case]]<-v
    # Retain L1 even when the transported shape or distribution fit fails.
    cmeta<-cbind(meta,Case=case,Family=family[1],Distance=a$sel$D[1],TiedFamilies=a$sel$ties[1],PointFitIssue=out$issue[1])
    q<-t(vapply(seq_len(ncol(v)),function(j)anchor_quantiles(v[,j],settings),numeric(7)))
    interval_scope<-ifelse(colnames(v)%in%colnames(fitted_params),"Point-selected family and successful distribution fit",
      ifelse(colnames(v)=="L1","Finite L1 draws",
        ifelse(colnames(v)%in%anchor_ratio_names,"Admissible ratio draws","Successful distribution fits; family can vary")))
    rows[[case]]<-cbind(cmeta[rep(1L,nrow(q)),,drop=FALSE],Metric=colnames(v),as.data.frame(q),IntervalScope=interval_scope)
    ok<-!is.na(family[-1]) & out$valid[-1]
    count<-table(factor(family[-1][ok],levels=names(nodes)))
    freqs[[case]]<-cbind(cmeta[rep(1L,length(count)),,drop=FALSE],BootstrapFamily=names(count),Fits=as.integer(count),
      RequestedDraws=settings$B,ValidFits=sum(ok),Frequency=as.integer(count)/settings$B)
    issue<-table(out$issue[-1]);fits_meta[[case]]<-cbind(cmeta[rep(1L,length(issue)),,drop=FALSE],Issue=names(issue),Draws=as.integer(issue))
  }
  list(scores=do.call(rbind,rows),frequency=do.call(rbind,freqs),issues=do.call(rbind,fits_meta),covariance=covariance$audit,
    differences=if(observed)NULL else anchor_case_differences(meta,paired_values,settings,
      c(Fixed=base_sel$family[1],Changing=changed$family[1])),
    region=cbind(meta,LCV=tau[1,1],Lskewness=tau[1,2],Lkurtosis=tau[1,3],focus_flow_cov_row(S),
      ValidRatioDraws=sum(!is.na(allowed[-1L]) & allowed[-1L] & focus_flow_ratio_valid(tau[-1L,,drop=FALSE])),
      ValidPoint=allowed[1]&&focus_flow_ratio_valid(tau)[1]),
    distances=cbind(meta[rep(1L,length(nodes)),,drop=FALSE],Family=names(nodes),Distance=as.numeric(changed$distances)),
    duration=anchor_duration_summary(meta,5L,tau,S,changed,allowed,settings))
}
anchor_run <- function(root,validation,inputs,out,settings,width=goat_window_size()){
  stopifnot(length(width)==1L,is.finite(width),width==as.integer(width),width>=4L)
  if(width!=goat_window_size())stop("Production width must equal the chronological calibration sample size.")
  if(!isTRUE(goat_roster_state$screened))stop("Production requires the automatic ratio screen before model selection.")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if(!is.null(inputs$index))utils::write.csv(inputs$index,file.path(out,"Retained_model_manifest.csv"),row.names=FALSE)
  utils::write.csv(data.frame(Model=goat_main_models(),Scenarios="ssp245; ssp585",
    WeightPerScenario=1/length(goat_main_models())),file.path(out,"Retained_model_weights.csv"),row.names=FALSE)
  z<-anchor_inputs(root,validation,inputs,width=width); obs<-z$obs; ay<-z$years; t0<-z$end; ss<-z$sources
  utils::write.csv(z$history_checks,file.path(out,"Historical_SSP_source_checks.csv"),row.names=FALSE)
  days<-c(1L,5L,7L); n<-settings$B+1L
  ov<-lapply(days,function(k)setNames(obs[[paste0("Min",k)]],obs$Year)); names(ov)<-as.character(days)
  if(any(anchor_get(ov[["5"]],ay)<=0))stop("Nonpositive Goat calibration flow cannot support multiplicative QDM")
  base_point<-lapply(ov,function(v)goat$ms_shape_stats(anchor_get(v,ay)))
  nodes<-goat$ms_family_nodes(step=.001)
  base_family<-anchor_select(matrix(base_point[["5"]]$tau,nrow=1),base_point[["5"]]$S,nodes)$family[1]
  if(is.na(base_family))stop("Could not fit a valid final observed anchor family")
  calibration<-do.call(rbind,lapply(ss,function(s){
    q<-anchor_get(s$flow,s$fy); g<-anchor_get(ov[["5"]],s$fy); p<-anchor_get(s$precip,s$py)
    if(any(q<=0))stop("Nonpositive QDM source-reference minimum: ",s$Series)
    tau<-anchor_lmom(matrix(p,nrow=1))$tau[1,];
    if(any(!is.finite(tau)))warning("Undefined precipitation ratios in ",s$Series)
    data.frame(Series=s$Series,Model=s$Model,Scenario=s$Scenario,Source=s$Source,AnchorYear=t0,
      AnchorStart=min(ay),AnchorN=width,AnchorYears=anchor_years(ay),QDMFitN=length(s$fy),QDMFitYears=anchor_years(s$fy),
      PrecipFitN=length(s$py),PrecipFitYears=anchor_years(s$py),AnchorL1=mean(anchor_get(ov[["5"]],ay)),
      QDMReferenceMean=mean(focus_qdm_values(q,g,q)),AnchorFamily=base_family,
      Ratio=anchor_ratio_names,ObservedRatio=as.numeric(base_point[["5"]]$tau),SourcePrecipRatio=as.numeric(tau),
      Multiplier=as.numeric(goat_tau_beta(5L)),Transfer="Regularized anchored difference",stringsAsFactors=FALSE,row.names=NULL)
  }))
  utils::write.csv(calibration,file.path(out,"Projection_source_calibration.csv"),row.names=FALSE,na="")
  coverage<-do.call(rbind,lapply(ss,function(s)data.frame(Series=s$Series,Source=s$Source,Scenario=s$Scenario,
    AnchorYear=t0,QDMFitN=length(s$fy),PrecipFitN=length(s$py),LastFlowYear=max(as.integer(names(s$flow))),
    LastPrecipYear=max(as.integer(names(s$precip))),LastCombinedEndpoint=max(s$ends),CombinedEndpoints=length(s$ends))))
  utils::write.csv(coverage,file.path(out,"Projection_source_coverage.csv"),row.names=FALSE)
  utils::write.csv(obs[match(ay,obs$Year),],file.path(out,sprintf("Projection_anchor_%d_observed_seasons.csv",width)),row.names=FALSE)
  raw_ledger<-do.call(rbind,lapply(ss,function(s){
    y<-sort(unique(c(s$fy,s$py)));data.frame(Series=s$Series,Year=y,Goat=ov[["5"]][as.character(y)],
      RawFlow=s$flow[as.character(y)],Precip=s$precip[as.character(y)],UsedQDM=y%in%s$fy,UsedPrecip=y%in%s$py,row.names=NULL)
  }))
  utils::write.csv(raw_ledger,file.path(out,"Projection_calibration_annual_pairs.csv"),row.names=FALSE,na="")
  message("Production anchor: ",min(ay),"–",t0," (",width," complete seasons); L1=",round(mean(anchor_get(ov[["5"]],ay)),4),"; family ",base_family)
  early<-obs$Year[seq.int(width,nrow(obs))]; endpoints<-sort(unique(c(early,unlist(lapply(ss,`[[`,"ends")))))
  one<-function(e){
    active<-Filter(function(s)e%in%s$ends,ss)
    # No simulated production values prior to the common observed endpoint.
    if(e<t0)active<-list()
    ledger<-list(anchor=ay)
    oy<-tail(obs$Year[obs$Year<=e],width)
    if(e<=t0)ledger$observed<-oy
    windows<-lapply(active,function(s)list(f=anchor_window(s$fy,s$future_f,e,width),p=anchor_window(s$py,s$future_p,e,width)))
    model_ledgers<-list()
    for(id in names(active)){
      s<-active[[id]];w<-windows[[id]]
      # The observed QDM reference uses a shared observed resample. The raw
      # free-running GCM is not a simultaneous weather observation; resample
      # its own annual values independently of observed years and other GCMs.
      ledger[[paste0(id,"_gr")]]<-s$fy
      part<-setNames(list(s$fy,s$py,w$f,w$p),paste0(id,c("_fr","_pr","_ft","_pt")))
      if(s$Source=="GCM")model_ledgers[[s$Model]]<-c(model_ledgers[[s$Model]],part)else ledger<-c(ledger,part)
    }
    ix<-goat_tau_projection_draw_ledgers(ledger,settings$B,as.integer(settings$seed+e))
    for(j in seq_along(model_ledgers)){
      # The two SSPs of a GCM use the same draw indices on their shared years.
      ix<-c(ix,anchor_draw_ledgers(model_ledgers[[j]],settings$B,as.integer(settings$seed+e+10000L*match(names(model_ledgers)[j],goat_archive_models()))))
    }
    baseline<-lapply(ov,function(v)goat_tau_projection_moments(goat_tau_projection_matrix(v,ix$anchor)))
    beta_draws<-setNames(lapply(days,function(k)goat_tau_projection_beta(k,ix,settings,e)),as.character(days))
    stopifnot(all(vapply(beta_draws,function(b)is.matrix(b)&&identical(dim(b),c(n,3L)),logical(1))))
    sample_counts<-do.call(rbind,lapply(names(ix),function(id)data.frame(EndYear=e,Ledger=id,Draw=0:settings$B,N=rowSums(!is.na(ix[[id]])),OriginalN=sum(!is.na(ix[[id]][1L,])))))
    # Use one exact empirical-bootstrap covariance for the anchor family metric.
    output<-list(); changes<-list()
    fixed_fits<-if(length(active))focus_flow_unit_fits(baseline[["5"]]$tau,rep(base_family,n))else NULL
    add<-function(id,meta,L1,taus,allowed,observed=FALSE){
      output[[id]]<<-anchor_summarize(meta,L1,taus[["5"]],baseline[["5"]]$tau,nodes,settings,
        at_anchor=e==t0,observed=observed,allowed=allowed[["5"]],base_cov=base_point[["5"]]$S,fixed_fits=fixed_fits)
      for(k in c("1","7")){
        a<-anchor_summarize(meta,L1,taus[[k]],baseline[[k]]$tau,nodes,settings,
          at_anchor=e==t0,observed=observed,allowed=allowed[[k]],base_cov=base_point[[k]]$S,duration=as.integer(k))
        output[[id]]$duration<<-rbind(output[[id]]$duration,a$duration)
        output[[id]]$covariance<<-rbind(output[[id]]$covariance,a$covariance)
      }
    }
    if(e<=t0){
      o<-lapply(ov,function(v)goat_tau_projection_moments(goat_tau_projection_matrix(v,ix$observed)))
      os<-list(Series="Measured Goat",Model="WSC 08NH004",Scenario="observed",Source="Observed")
      meta<-anchor_meta(os,e,oy,integer(),ay,integer(),t0)
      add("Observed",meta,o[["5"]]$L1,lapply(o,`[[`,"tau"),lapply(o,function(x)rep(TRUE,n)),TRUE)
    }
    for(id in names(active)){
      s<-active[[id]];w<-windows[[id]];getix<-function(x)ix[[paste0(id,"_",x)]]
      # Refits QDM in every draw on the available matched final-anchor years.
      fref<-goat_tau_projection_matrix(s$flow,getix("fr"));gref<-goat_tau_projection_matrix(ov[["5"]],getix("gr")); ft<-goat_tau_projection_matrix(s$flow,getix("ft"))
      q0<-goat_tau_projection_qdm_batch(fref,gref,fref);qt<-goat_tau_projection_qdm_batch(ft,gref,fref)
      L1<-baseline[["5"]]$L1*qt/q0
      pr<-goat_tau_projection_moments(goat_tau_projection_matrix(s$precip,getix("pr")))$tau
      pt<-goat_tau_projection_moments(goat_tau_projection_matrix(s$precip,getix("pt")))$tau
      delta<-pt-pr;delta[!is.finite(delta)]<-NA_real_
      # The shared observed anchor is preserved exactly in every draw.
      if(e==t0){L1<-baseline[["5"]]$L1;delta[,]<-0}
      taus<-setNames(lapply(names(baseline),function(k)baseline[[k]]$tau+beta_draws[[k]]*delta),names(baseline))
      if(e==t0)taus<-lapply(baseline,`[[`,"tau")
      allowed<-lapply(taus,focus_flow_ratio_valid)
      meta<-anchor_meta(s,e,w$f,w$p,s$fy,s$py,t0)
      changes[[id]]<-list(L1=L1,tau=taus,valid=allowed,meta=meta)
      add(id,meta,L1,taus,allowed)
    }
    for(sc in c("ssp245","ssp585")){
      a<-Filter(function(x)x$meta$Scenario==sc,changes)
      if(!length(a))next
      if(length(a)!=length(goat_main_models()) ||
         !setequal(vapply(a,function(x)as.character(x$meta$Model),character(1)),goat_main_models()))
        stop("Expected all ",length(goat_main_models())," automatically retained members for ensemble ",sc," in ",e)
      mu<-Reduce(`+`,lapply(a,`[[`,"L1"))/length(a)
      tau<-setNames(lapply(as.character(days),function(k)Reduce(`+`,lapply(a,function(x)x$tau[[k]]))/length(a)),as.character(days))
      valid<-setNames(lapply(as.character(days),function(k)Reduce(`&`,lapply(a,function(x)x$valid[[k]]))&focus_flow_ratio_valid(tau[[k]])),as.character(days))
      meta<-a[[1]]$meta;meta$Series<-paste("Ensemble",sc);meta$Model<-"Ensemble";meta$Source<-"Ensemble"
      # Exact member ledgers are exported individually. GCMs normally match.
      for(k in c("FlowYears","PrecipYears","QDMFitYears","PrecipFitYears"))if(length(unique(vapply(a,function(x)as.character(x$meta[[k]]),character(1))))!=1L)meta[[k]]<-"See individual member ledgers"
      id<-paste0("Ensemble_",sc)
      add(id,meta,mu,tau,valid)
      # The individual blocks below are recomputed on ONE regional draw set.
      # Standalone member covariances can use different admissibility subsets
      # and therefore must not be combined with these regional cross blocks.
      joint<-lapply(as.character(days),function(k){
        member_tau<-setNames(lapply(a,function(x)x$tau[[k]]),vapply(a,function(x)as.character(x$meta$Model),character(1)))
        anchor_regional_covariance_audit(member_tau,rep(1/length(a),length(a)),tau[[k]],valid[[k]],meta,as.integer(k))
      })
      output[[id]]$regional_checks<-do.call(rbind,lapply(joint,`[[`,"checks"))
      output[[id]]$regional_blocks<-do.call(rbind,lapply(joint,`[[`,"blocks"))
    }
    if(e==t0){
      # All point fits and every valid bootstrap draw at the anchor share the
      # same observed distribution. Compare reported intervals numerically.
      ref<-output$Observed$scores;ref<-ref[match(c("L1",anchor_ratio_names,"Q05","Q50","Q95","P_lt_0","P_lt_2.7","P_lt_3.7"),ref$Metric),]
      for(id in setdiff(names(output),"Observed"))for(case in c("Fixed","Changing")){
        v<-output[[id]]$scores;v<-v[v$Case==case,];v<-v[match(ref$Metric,v$Metric),]
        stopifnot(isTRUE(all.equal(unname(as.matrix(v[c("Estimate","Lower95","Upper95")])),unname(as.matrix(ref[c("Estimate","Lower95","Upper95")])),tolerance=1e-10,check.attributes=FALSE)))
      }
    }
    if(length(output))output[[1L]]$sample_counts<-sample_counts
    if(e%%10L==0L||e==t0)message("Anchored projection window ending ",e)
    output
  }
  # Run endpoint-level jobs in parallel on Unix; preserve deterministic seeds.
  workers<-if(.Platform$OS.type=="windows")1L else min(settings$cores,length(endpoints))
  ans<-if(workers>1L)parallel::mclapply(endpoints,one,mc.cores=workers,mc.preschedule=TRUE)else lapply(endpoints,one)
  if(any(vapply(ans,inherits,logical(1),"try-error")))stop("Anchored projection worker failed: ",paste(ans[vapply(ans,inherits,logical(1),"try-error")],collapse="\n"))
  # Each nested result is a named source record. Do not recursively flatten data frames.
  records<-do.call(c,ans)
  combine<-function(k){a<-do.call(rbind,lapply(records,`[[`,k));rownames(a)<-NULL;a}
  sample_counts<-combine("sample_counts")
  count_connection<-gzfile(file.path(out,"Projection_bootstrap_sample_counts.csv.gz"),"wt")
  tryCatch(utils::write.csv(sample_counts,count_connection,row.names=FALSE,na=""),finally=close(count_connection))
  tables<-list(scores=combine("scores"),frequency=combine("frequency"),issues=combine("issues"),region=combine("region"),distances=combine("distances"),duration=combine("duration"),differences=combine("differences"),
    covariance=combine("covariance"),regional_checks=combine("regional_checks"),regional_blocks=combine("regional_blocks"))
  a<-tables$scores[tables$scores$Metric=="L1"&tables$scores$Case=="Fixed",]
  b<-tables$scores[tables$scores$Metric=="L1"&tables$scores$Case=="Changing",]
  k<-function(d)paste(d$Series,d$EndYear,sep="|")
  stopifnot(!anyDuplicated(k(a)),setequal(k(a),k(b)))
  b<-b[match(k(a),k(b)),]
  stopifnot(isTRUE(all.equal(unname(as.matrix(a[c("Estimate","Lower95","Upper95")])),unname(as.matrix(b[c("Estimate","Lower95","Upper95")])),tolerance=1e-12,check.attributes=FALSE)))
  writeLines(c("Anchor: all observed, Arrow, PNWNAmet, member and ensemble point estimates and bands agree at final observed window.","All fixed/changing L1 traces and bands agree.",paste0("Automatically retained GCMs in each ensemble: ",length(goat_main_models()),"; excluded after ratio screening: ",if(length(goat_excluded_models()))paste(goat_excluded_models(),collapse=", ")else"none", ".")),file.path(out,"Projection_integration_checks.txt"))
  names_out<-c(scores="Rolling_anchored_estimates.csv",frequency="Bootstrap_family_frequencies.csv",issues="Bootstrap_fit_issues.csv",region="Joint_ratio_centres_covariance.csv",distances="Family_Mahalanobis_distances.csv",duration="Duration_family_chronology.csv",differences="Rolling_anchored_case_differences.csv",
    covariance="Covariance_audit.csv",regional_checks="Regional_covariance_checks.csv",regional_blocks="Regional_covariance_blocks.csv")
  for(k in names(tables))utils::write.csv(tables[[k]],file.path(out,names_out[k]),row.names=FALSE,na="")
  writeLines(c("PRODUCTION PROJECTIONS — regularized split-selected precipitation transfer",
    paste0("Common anchor: last ",width," complete approved Goat seasons; width equals the early-half paired calibration sample size: ",anchor_years(ay)),
    paste0("Observed anchor L1: ",mean(anchor_get(ov[["5"]],ay)),"; fixed point family: ",base_family),
    "For each source, QDM is fitted on its available matched years within this anchor (no earlier years).",
    "L1(t)=Goat anchor L1 * mean(QDM source target)/mean(QDM source anchor). QDM uses type-5 reference quantiles and average target ranks.",
    "tau_r(t)=Goat anchor tau_r + selected beta_r * (source precipitation target tau_r-source precipitation anchor tau_r), with August–September totals. Each duration uses its jointly selected regularized three-coefficient vector from the observed chronological 50/50 split.",
    "Arrow uses observed Creston precipitation; PNWNAmet and each GCM use their own precipitation and routed discharge.",
    paste0("Separate explicit flow and precipitation ledgers start from available anchor years and append complete post-anchor seasons, retaining the latest at most ",width,"; shorter source overlap grows to that width. Report only endpoints with both sources available. No values are invented."),
    "Source years before the anchor not in the observed ledger are excluded. No production forecast is drawn before gauge closure.",
    "Both fixed and changing shape cases have identical L1. Fixed family is selected at the observed anchor and held fixed; fixed ratios are resampled but do not change within a draw. Changing family is reselected in each valid draw after the anchor. All cases coincide at the anchor.",
    "Equal-weight GCM ensemble averages member L1 and ratios within each draw, retaining common anchor uncertainty; all automatically retained members must have valid target ratios for changing-shape fits. The central-target screen determines membership before production averaging, under the same rule for every candidate. A failure in either SSP excludes that model under both SSPs. No further member is silently dropped.",
    paste0(settings$B," bootstrap replicates. The selected-coefficient bootstrap bank and observed/coeval historical source samples share the same paired annual multiplicities. Restricting a full paired-record draw to an overlapping subset produces variable bootstrap sample sizes; these are reported in Projection_bootstrap_sample_counts.csv.gz. Extra coeval years are resampled in shared membership strata. Free-running GCMs remain independently resampled by model, matching SSPs share year indices, and each uses the common observed QDM reference resample."),
    "Paired annual seasons are assumed exchangeable within the early and later chronological blocks. The original sample sizes and exact year ledgers define every point estimate. Bootstrap subsets may have different counts after restriction; fewer than four seasons produce an undefined L-moment estimate, retained as a failed draw. GCM source/target shared-year strata preserve their fixed counts. Bands are pointwise; no simultaneous coverage is asserted.",
    "For projected transferred targets after the anchor, the family-ranking covariance uses admissible bootstrap ratio draws. Individual sources use their own admissibility event; ensembles use the common event that every retained member and the ensemble average are admissible. The same event is passed to family fitting. This is explicit conditional inference, not a correction that restores unconditional coverage.",
    "Covariance_audit.csv reports the single covariance used, admissible and rejected draw counts, and separate 2D/3D positive-definiteness flags. Rejected triplets are not clipped or replaced.",
    "Regional_covariance_blocks.csv contains full within-member and cross-member 3x3 blocks on identical joint draws. Off-diagonal blocks are not symmetric individually. On the common admissible draw set, Regional_covariance_checks.csv verifies covariance of the regional average equals A Omega A-transpose. The diagonal blocks on a regional mask need not equal standalone member covariance calculated on a member-specific mask.",
    "The observed anchor keeps the original exact empirical-bootstrap covariance of L-moments plus the first-order ratio delta method. Other observed windows use sample covariance of admissible ratio triplets. Anchor family selection and year-stratified bootstrap outcome intervals are distinct calculations. At the anchor the two production options still coincide exactly.",
    "The family metric is estimated once per endpoint and held fixed for bootstrap reselection (no nested bootstrap); the covariance estimate itself is not independently re-estimated in each draw.",
    "Unrestricted theoretical family grid: GEV, GLO, GNO, GPA, PE3. Profile over unrestricted L-CV using marginal 2D covariance. Only the L-skewness/L-kurtosis covariance must be positive definite for this ranking; full 3D region validity is reported separately. This is an adaptation of covariance-weighted family ranking, not the full bias-corrected 2015 acceptance procedure. No ratio clipping, denominator floor, fallback family or flow-support truncation. Negative modelled flow quantiles remain diagnostic.",
    "95% percentile limits are conditional on finite/successful draws, with valid/requested counts and failure reasons. Figures draw bands only for finite point estimates with at least 400 successful draws; HighSuccess flags >=95% success.",
    "Uncertainty is conditional on model ensemble, selected predictor, annual exchangeability, source availability and successful admissible fits. Shared-anchor and within-source dependence are preserved by aligned draws, including dependence between L1 and shape in fitted outcomes. Additional structural dependence between climate models and model-selection uncertainty are not estimated.",
    "Parameter intervals condition on the point-selected family and successful fitting. They never pool incompatible parameter meanings across families; diagnostic traces and ribbons break at family changes. Quantiles and shortfall probabilities retain all successfully fitted bootstrap families.",
    "Annual shortfall probability F(q) for thresholds 0, 2.7 and 3.7 m3/s; Q05/Q50/Q95 are fitted five-day September minima quantiles. Distribution parameter fits and 1-,5-,7-day shape/family chronology are exported.",
    "The selected regularized coefficient vectors are calibrated using both halves of the paired record. Their split-period scores are apparent calibration performance, not independent held-out validation. Selected coefficients and complete bootstrap selection audits are under Tables/Historical_validation/Observed."),file.path(out,"Projection_methods.txt"))
  tables$anchor<-list(years=ay,end=t0,family=base_family)
  anchor_check_case_differences(tables)
  writeLines(anchor_comparison_method_lines(),file.path(out,"Comparison_methods.txt"))
  key<-data.frame(Family=c("GEV","GLO","GNO","GPA","PE3"),
    Parameter1=c(rep("Location",4),"Mean"),
    Parameter2=c(rep("Scale",4),"Standard deviation"),
    Parameter3=c(rep("Shape",4),"Skew"),
    SlotsInEstimateCSV=c(rep("Location; Scale; Shape",5)),
    Interpretation="lmomco parameterization; consult Family before comparing parameter slots")
  utils::write.csv(key,file.path(out,"Fitted_parameter_key.csv"),row.names=FALSE)
  # The scientific outcomes are fitted probabilities and quantiles. Fitted
  # parameter names are family-specific, especially mean/SD/skew for PE3.
  labels<-tables$scores[tables$scores$Metric%in%c("Location","Scale","Shape"),]
  j<-match(labels$Family,key$Family)
  col<-match(labels$Metric,c("Location","Scale","Shape"))
  labels$FittedParameterName<-as.matrix(key[c("Parameter1","Parameter2","Parameter3")])[cbind(j,col)]
  utils::write.csv(labels,file.path(out,"Rolling_fitted_parameters.csv"),row.names=FALSE,na="")
  tables
}
# Clean, consistent Latin Modern graphics. All historical and future sources
# shown on the same axes, with source-specific conditional uncertainty.
# Page layouts reserve a full-width strip for legends rather than shrinking them
# into one data panel or putting explanations in a tiny page footer.
paper_panel_layout <- function(nrows, legend_height=.38, mar=c(2.4,4.2,1.9,1),
                               oma=c(.25,.25,2.5,.25)) {
  ids <- matrix(c(seq_len(2L*nrows),rep(2L*nrows+1L,2L)),ncol=2L,byrow=TRUE)
  graphics::layout(ids,heights=c(rep(1,nrows),legend_height))
  graphics::par(mar=mar,oma=oma,mgp=c(2.3,.65,0),tcl=-.2,bty="l",family=paper_font())
}
paper_legend_panel <- function() {
  graphics::par(mar=rep(0,4),xpd=FALSE)
  graphics::plot.new()
  graphics::plot.window(xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i")
}
paper_arrow_label <- "Arrow (QDM) L1 and Creston"
paper_source_colours <- c(Observed="#222222",Arrow="#8060A0",Weather="#AE6D31",Ensemble="#32678A")
paper_source_legend <- function(y=.75,observed=TRUE,member=NULL,traces=FALSE,cex=.95) {
  labs <- c(Observed="Goat observed",Arrow=paper_arrow_label,Weather="Weather-driven VIC",Ensemble="GCM ensemble")
  cols <- paper_source_colours
  if(!observed) {labs<-labs[names(labs)!="Observed"];cols<-cols[names(cols)!="Observed"]}
  if(!is.null(member)) {labs<-c(labs,member);cols<-c(cols,unname(focus_trace_palette[member]))}
  if(traces) {labs<-c(labs,"Individual GCMs (thin lines)");cols<-c(cols,"gray55")}
  graphics::legend(.5,y,legend=unname(labs),col=unname(cols),lty=1,lwd=1.65,
    xjust=.5,yjust=.5,ncol=length(labs),bty="n",cex=cex,seg.len=2,x.intersp=.7)
}
paper_case_legend <- function(y=.29,cex=.95) {
  # The line type identifies the distribution treatment; the colour identifies
  # the source. Both cases have separate pointwise conditional bootstrap bands.
  graphics::legend(.5,y,legend=c("Changing family and shape","Fixed family and shape (L1 only)",
    "95% bootstrap interval","Observed anchor"),col=c("gray25","gray25","#B5C6D3","gray55"),
    lty=c(1,2,NA,3),lwd=c(1.7,1.7,NA,1),pch=c(NA,NA,15,NA),pt.cex=2,
    xjust=.5,yjust=.5,ncol=4L,bty="n",cex=cex,seg.len=2.2,x.intersp=.7)
}
anchor_plot_series <- function(z,colour,lty=1,lwd=1.25,band=TRUE,alpha=.13,line=TRUE){
  z<-z[order(z$EndYear),,drop=FALSE];x<-z$EndYear;y<-z$Estimate
  is_parameter<-"Metric"%in%names(z) && nrow(z)>0L && all(z$Metric%in%c("Location","Scale","Shape"))
  runs<-if(nrow(z))cumsum(c(TRUE,diff(x)!=1L))else integer()
  if(is_parameter && nrow(z)>1L){
    f<-as.character(z$Family);f[is.na(f)]<-"Unavailable"
    runs<-cumsum(c(TRUE,f[-1L]!=f[-length(f)] | diff(x)!=1L))
  }
  good<-is.finite(z$Lower95)&is.finite(z$Upper95)&!is.na(z$BandAvailable)&z$BandAvailable==1
  if(band&&any(good)){
    at<-which(good)
    groups<-split(at,cumsum(c(TRUE,diff(at)!=1L | diff(runs[at])!=0L)))
    fill<-grDevices::adjustcolor(colour,alpha.f=alpha)
    for(i in groups)if(length(i)>1L)graphics::polygon(c(x[i],rev(x[i])),c(z$Lower95[i],rev(z$Upper95[i])),col=fill,border=NA)
      else graphics::segments(x[i],z$Lower95[i],x[i],z$Upper95[i],col=fill,lwd=1.4)
  }
  if(line)for(i in split(seq_along(x),runs)){
    graphics::lines(x[i],y[i],col=colour,lty=lty,lwd=lwd)
    if(sum(is.finite(y[i]))==1L){
      j<-i[is.finite(y[i])]
      graphics::points(x[j],y[j],col=colour,pch=16,cex=.5)
    }
  }
}
anchor_plot_panels <- function(tables,path,metrics,labels,title,mode="overview",cases=c("Fixed","Changing")){
  d<-tables$scores; t0<-tables$anchor$end
  colors<-paper_source_colours
  scs<-c("ssp245","ssp585");models<-sort(unique(d$Model[d$Source=="GCM"]))
  paper_pdf(path,width=14,height=if(length(metrics)==4L)12.2 else 10.6,pointsize=12)
  on.exit(grDevices::dev.off(),add=TRUE)
  groups<-if(mode=="member")as.list(models)else list(NULL)
  for(g in groups){
    paper_panel_layout(length(metrics),legend_height=.43)
    for(j in seq_along(metrics))for(sc in scs){
      z<-d[d$Metric==metrics[j]&d$Case%in%c("Observed",cases),]
      if(mode=="overview")z<-z[z$Source!="GCM",] else if(mode=="member")z<-z[z$Source!="GCM"|z$Model==g,]
      show<-z$Source!="GCM"|mode=="member"; lim<-c(z$Estimate,z$Lower95[show&z$BandAvailable==1],z$Upper95[show&z$BandAvailable==1]);lim<-lim[is.finite(lim)]
      yr<-if(startsWith(metrics[j],"P_lt"))c(0,1)else if(length(lim))range(lim)else c(0,1)
      if(diff(yr)==0)yr<-yr+c(-.05,.05)*max(1,abs(yr[1]))
      z<-z[z$Scenario%in%c(sc,"weather","station","observed"),]
      graphics::plot(NA,xlim=range(d$EndYear),ylim=yr,xlab="",ylab=labels[j],main=paste0("(",letters[(j-1L)*2L+match(sc,scs)],") ",if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5"),cex.main=.96)
      # Draw ribbons first and all lines last, so a later ribbon cannot hide
      # the fixed/fully changing lines of another source.
      for(draw_lines in c(FALSE,TRUE)){
        if(draw_lines){
          graphics::abline(v=t0,col="gray55",lty=3)
          if(mode=="traces")for(m in models){
            a<-z[z$Source=="GCM"&z$Model==m&z$Case=="Changing",];if(nrow(a))anchor_plot_series(a,focus_trace_palette[m],band=FALSE,lwd=.65)
          }
        }
        for(src in c("Ensemble","Weather","Arrow","GCM","Observed"))for(case in c("Fixed","Changing","Observed")){
          if(src=="GCM"&&mode!="member")next
          a<-z[z$Source==src&z$Case==case,];if(!nrow(a))next
          col<-if(src=="GCM")focus_trace_palette[g]else colors[src]
          anchor_plot_series(a,col,lty=if(case=="Fixed")2 else 1,
            lwd=if(src=="Observed")1.7 else if(src%in%c("Ensemble","GCM"))1.55 else 1.3,
            band=!draw_lines,line=draw_lines,alpha=if(case=="Fixed").10 else .17)
        }
      }
    }
    paper_legend_panel()
    paper_source_legend(member=if(mode=="member")g else NULL,traces=mode=="traces")
    paper_case_legend()
    graphics::mtext(paste(title,if(mode=="member")paste("—",g)else ""),3,outer=TRUE,line=.75,font=2,cex=1.15)
  }
  invisible(path)
}
# Manuscript overview: all retained members, two visually distinct ensemble
# cases and aligned annual point-selected family tiles. Plot-only; uses the
# existing production score table, never refits or changes a scientific result.
anchor_ensemble_style <- function() {
  list(case=c(Fixed="#32678A",Changing="#A44736"),
       member=c("CNRM-ESM2-1"="#577FA5","FGOALS-g3"="#B58B35",
         "IPSL-CM6A-LR"="#35958C","MIROC-ES2L"="#709A50",
         "MPI-ESM1-2-HR"="#8C659C","MRI-ESM2-0"="#609AAB",
         "NorESM2-LM"="#87934B","TaiESM1"="#BD7190","UKESM1-0-LL"="#947052"),
       proxy=paper_source_colours[c("Observed","Arrow","Weather")],
       ensemble_alpha=c(Fixed=.22,Changing=.20), member_alpha=.045,
       family=theory_surface_style$colours[c("GEV","GLO","GNO","GPA","PE3")],
       missing="#E5E5E5", anchor="#888888")
}

anchor_timeline_style <- function(timeline) {
  key <- data.frame(
    Event=c("Observed anchor","Weather VIC ends","SSP forcing begins",
            "Arrow proxy ends","First post-anchor window","First SSP-only window"),
    Colour=c("#353535","#AE6D31","#477AA6","#8060A0","#407B65","#35567D"),
    Lty=c(1L,2L,3L,4L,5L,6L),Lwd=rep(.90,6L),stringsAsFactors=FALSE)
  i<-match(names(timeline),key$Event)
  stopifnot(!anyNA(i))
  key[i,,drop=FALSE]
}

# Do not bridge missing windows or invent uncertainty limits. Render a single
# available interval as a vertical segment and a single point as a point.
anchor_ensemble_layer <- function(z,colour,lty=1L,lwd=1,alpha=.15,
                                  line=TRUE,band=TRUE,edge=FALSE,line_alpha=1,calendar_gap=TRUE) {
  if(!nrow(z))return(invisible(NULL))
  z<-z[order(z$EndYear),,drop=FALSE]
  x<-z$EndYear
  stopifnot(!anyDuplicated(x))
  runs<-function(ok){
    i<-which(!is.na(ok)&ok)
    if(!length(i))return(list())
    split(i,cumsum(c(TRUE,diff(i)!=1L|(calendar_gap & diff(x[i])!=1L))))
  }
  ink<-grDevices::adjustcolor(colour,alpha.f=line_alpha)
  if(band){
    fill<-grDevices::adjustcolor(colour,alpha.f=alpha)
    ok<-!is.na(z$BandAvailable)&z$BandAvailable==1L&is.finite(z$Lower95)&is.finite(z$Upper95)&is.finite(z$Estimate)
    for(i in runs(ok)){
      if(length(i)>1L){
        graphics::polygon(c(x[i],rev(x[i])),c(z$Lower95[i],rev(z$Upper95[i])),col=fill,border=NA)
        if(edge){
          e<-grDevices::adjustcolor(colour,alpha.f=.67)
          graphics::lines(x[i],z$Lower95[i],col=e,lty=lty,lwd=.55)
          graphics::lines(x[i],z$Upper95[i],col=e,lty=lty,lwd=.55)
        }
      } else graphics::segments(x[i],z$Lower95[i],x[i],z$Upper95[i],col=fill,lwd=1.4)
    }
  }
  if(line)for(i in runs(is.finite(z$Estimate))){
    if(length(i)>1L)graphics::lines(x[i],z$Estimate[i],col=ink,lty=lty,lwd=lwd)
    else graphics::points(x[i],z$Estimate[i],col=ink,pch=16,cex=.45)
  }
  invisible(NULL)
}

# Use point-selected families, not the modal family of the bootstrap draws.
# The Q50 row contains the same selected family as all other outcome rows.
anchor_ensemble_figure_data <- function(tables,metrics){
  needed<-c("Source","Model","Scenario","Case","EndYear","Metric","Family","Estimate","Lower95","Upper95","BandAvailable")
  stopifnot(all(needed%in%names(tables$scores)),length(metrics)==3L)
  d<-tables$scores[,needed,drop=FALSE]
  t0<-as.integer(tables$anchor$end); fixed<-as.character(tables$anchor$family)
  scs<-c("ssp245","ssp585")
  members<-sort(unique(as.character(d$Model[d$Source=="GCM"])))
  stopifnot(length(t0)==1L,is.finite(t0),length(fixed)==1L,!is.na(fixed),
            length(members)>0L,!anyNA(members),!anyNA(d$EndYear))
  for(sc in scs){
    stopifnot(setequal(members,unique(as.character(d$Model[d$Source=="GCM"&d$Scenario==sc]))),
              length(unique(d$Model[d$Source=="Ensemble"&d$Scenario==sc]))==1L)
  }
  # Historical observed fits use Case=Observed; projected fits use Changing.
  # The same historical record is displayed in both SSP columns.
  family_rows<-function(metric){
    projected<-d$Source%in%c("GCM","Ensemble","Arrow","Weather") & d$Case=="Changing" & d$Scenario%in%c(scs,"station","weather")
    measured<-d$Source=="Observed" & d$Case=="Observed" & d$Scenario=="observed"
    d[d$Metric==metric & (projected|measured),,drop=FALSE]
  }
  f<-family_rows("Q50")
  f$Family<-as.character(f$Family)
  f$Family[is.na(f$Family)|!nzchar(f$Family)]<-NA_character_
  f$ID<-ifelse(f$Source=="Observed","Goat observed",
    ifelse(f$Source=="Arrow","Arrow + Creston",ifelse(f$Source=="Weather","Weather-driven VIC",
      ifelse(f$Source=="Ensemble","Ensemble",as.character(f$Model)))))
  observed_f<-f[f$Source=="Observed",,drop=FALSE]
  stopifnot(nrow(observed_f)>0L,all(observed_f$EndYear<=t0),
            any(observed_f$EndYear==t0),!anyDuplicated(observed_f$EndYear))
  stopifnot(nrow(f)>0L,!anyDuplicated(f[c("Scenario","ID","EndYear")]),
            all(is.na(f$Family)|f$Family%in%names(anchor_ensemble_style()$family)))
  # Verify that every outcome metric uses the very same point-selection record.
  ckey<-function(x)paste(x$Source,x$Model,x$Scenario,x$EndYear,sep="|")
  for(metric in metrics){
    a<-family_rows(metric)
    stopifnot(!anyDuplicated(ckey(a)),setequal(ckey(a),ckey(f)))
    v<-as.character(a$Family[match(ckey(f),ckey(a))]);v[is.na(v)|!nzchar(v)]<-NA_character_
    stopifnot(identical(unname(v),unname(f$Family)))
  }
  ff<-d[d$Metric=="Q50"&d$Case=="Fixed"&d$Source%in%c("GCM","Ensemble"),,drop=FALSE]
  stopifnot(nrow(ff)>0L,all(!is.na(ff$Family)&as.character(ff$Family)==fixed))
  stopifnot(all(metrics%in%d$Metric))
  d<-d[d$Metric%in%metrics & d$Case%in%c("Observed","Fixed","Changing"),,drop=FALSE]
  # Endpoints are taken from the saved production outputs, not extended.
  last<-function(src){y<-d$EndYear[d$Source==src];if(length(y))max(y)else NA_integer_}
  raw<-tables$scores
  g<-raw[raw$Source=="GCM" & raw$Case=="Changing" & raw$Metric=="Q50",,drop=FALSE]
  first_complete_after<-function(start){
    if(!all(c("FlowYears","PrecipYears")%in%names(g))||!nrow(g))return(NA_integer_)
    valid<-function(v){y<-suppressWarnings(as.integer(strsplit(trimws(v),"[[:space:]]+")[[1L]]));
      length(y)==length(tables$anchor$years) && !anyNA(y) && !anyDuplicated(y) && all(y>=start)}
    ok<-vapply(g$FlowYears,valid,logical(1)) & vapply(g$PrecipYears,valid,logical(1))
    cohort<-split(ok,g$EndYear)
    pass<-vapply(cohort,function(v)length(v)==2L*length(members)&&all(v),logical(1))
    if(any(pass))min(as.integer(names(cohort)[pass]))else NA_integer_
  }
  timeline<-c("Observed anchor"=t0,"Weather VIC ends"=last("Weather"),
    "SSP forcing begins"=2015L,"Arrow proxy ends"=last("Arrow"),
    "First post-anchor window"=first_complete_after(t0+1L),
    "First SSP-only window"=first_complete_after(2015L))
  xlim<-range(d$EndYear)+c(-.5,.5)
  timeline<-timeline[is.finite(timeline)&timeline>=xlim[1]&timeline<=xlim[2]]
  list(scores=d,families=f,members=members,scenarios=scs,t0=t0,fixed=fixed,
       timeline=timeline,xlim=xlim)
}

anchor_ensemble_family_strip <- function(f,sc,members,t0,xlim,style,ticks){
  ids<-c("Goat observed","Arrow + Creston","Weather-driven VIC","Ensemble",members);ny<-length(ids)
  graphics::plot(NA_real_,NA_real_,type="n",xlim=xlim,ylim=c(.5,ny+.5),
                 xlab="",ylab="",axes=FALSE,xaxs="i",yaxs="i")
  for(i in seq_along(ids)){
    a<-f[f$ID==ids[i]&f$Scenario%in%c(sc,"observed","station","weather"),,drop=FALSE]
    if(!nrow(a))next
    a<-a[order(a$EndYear),,drop=FALSE]; stopifnot(!anyDuplicated(a$EndYear))
    years<-a$EndYear; col<-unname(style$family[a$Family]);col[is.na(col)]<-style$missing
    y<-ny-i+1L
    # Merge neighbouring same-family cells into borderless rectangles. Actual
    # missing endpoint years stay white, rather than fabricating a selection.
    group<-cumsum(c(TRUE,diff(years)!=1L | col[-1L]!=col[-length(col)]))
    for(j in split(seq_along(years),group))
      graphics::rect(min(years[j])-.5,y-.40,max(years[j])+.5,y+.40,col=col[j[1L]],border=NA)
  }
  graphics::axis(1,at=ticks,cex.axis=.92)
  label_col<-c(style$proxy[c("Observed","Arrow","Weather")],"#333333",style$member[members])
  display_ids<-ids
  display_ids[ids=="Arrow + Creston"]<-paper_arrow_label
  for(i in seq_along(ids))graphics::axis(2,at=ny-i+1L,labels=display_ids[i],las=1,tick=FALSE,
    line=-.15,cex.axis=.85,col.axis=unname(label_col[i]))
  graphics::box(bty="l",col="#383838",lwd=.7)
  graphics::mtext("Selected PD family (changing case and observed)",side=3,line=.4,adj=0,font=2,cex=.91)
}

# Keys pair each line and ribbon; model colours are distinct from family tiles.
anchor_ensemble_overview_legend <- function(style,fixed,members,timeline){
  paper_legend_panel()
  key<-function(x,y,lab,col,lty=1,lwd=1.5,alpha=.2,both=FALSE){
    w<-.034;hh<-.023
    graphics::rect(x,y-hh,x+w,y+hh,border=NA,col=grDevices::adjustcolor(col,alpha.f=alpha))
    if(both){
      graphics::segments(x,y-.010,x+w,y-.010,col=col,lwd=lwd,lty=1)
      graphics::segments(x,y+.010,x+w,y+.010,col=col,lwd=lwd,lty=2)
    }else graphics::segments(x,y,x+w,y,col=col,lwd=lwd,lty=lty)
    graphics::text(x+w+.008,y,lab,adj=c(0,.5),cex=.88)
  }
  graphics::text(.5,.955,"Ribbons: conditional 95% bootstrap intervals",cex=.96,font=2)
  key(.035,.875,paste0("Ensemble: fixed family (",fixed,") and standardized shape; L1 only"),style$case["Fixed"],2,2.1,style$ensemble_alpha["Fixed"])
  key(.535,.875,"Ensemble: changing family and standardized shape",style$case["Changing"],1,2.1,style$ensemble_alpha["Changing"])
  key(.035,.78,"Goat observed",style$proxy["Observed"],1,1.5,.15)
  key(.355,.78,paper_arrow_label,style$proxy["Arrow"],1,1.15,.10,both=TRUE)
  key(.675,.78,"Weather-driven VIC",style$proxy["Weather"],1,1.15,.10,both=TRUE)
  graphics::text(.035,.69,"Individual GCMs (solid: changing; dashed: fixed)",adj=c(0,.5),font=2,cex=.88)
  for(i in seq_along(members)){
    x<-.035+.242*((i-1L)%%4L); y<-.61-.090*((i-1L)%/%4L)
    key(x,y,members[i],style$member[members[i]],lwd=.95,alpha=.13,both=TRUE)
  }
  graphics::text(.035,.31,"Selected family:",adj=c(0,.5),font=2,cex=.89)
  swatch<-function(x,lab,col){
    graphics::rect(x,.286,x+.022,.334,col=col,border=NA)
    graphics::text(x+.029,.31,lab,adj=c(0,.5),cex=.87)
  }
  for(i in seq_along(style$family))swatch(.19+.103*(i-1L),names(style$family)[i],style$family[i])
  swatch(.72,"No selection",style$missing)
  dates<-anchor_timeline_style(timeline)
  for(i in seq_along(timeline)){
    x<-.035+.325*((i-1L)%%3L); y<-.185-.09*((i-1L)%/%3L)
    graphics::segments(x,y,x+.036,y,col=dates$Colour[i],lty=dates$Lty[i],lwd=dates$Lwd[i])
    graphics::text(x+.044,y,paste0(timeline[i],": ",names(timeline)[i]),adj=c(0,.5),cex=.85)
  }
}

anchor_plot_ensemble_overview <- function(tables,path,metrics,labels,title){
  stopifnot(length(labels)==length(metrics))
  dat<-anchor_ensemble_figure_data(tables,metrics)
  d<-dat$scores; style<-anchor_ensemble_style(); xlim<-dat$xlim
  dates<-anchor_timeline_style(dat$timeline)
  ticks<-pretty(xlim,n=7);ticks<-ticks[ticks>=xlim[1]&ticks<=xlim[2]]
  # Dynamic family-panel height allows all candidate roster sizes, not just 8.
  hfamily<-max(.94,.13*(length(dat$members)+4L))
  heights<-c(1,1,1,hfamily,1.14)
  paper_pdf(path,width=14,height=2.85*sum(heights)+.25,pointsize=12)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::layout(matrix(c(1:8,9L,9L),ncol=2L,byrow=TRUE),heights=heights)
  graphics::par(oma=c(.1,.08,2.5,.08),mgp=c(2.4,.62,0),tcl=-.22,
                family=paper_font(),lend="round",ljoin="round",fg="#222222")
  # A common vertical scale for the two SSP panels in each row. Include all
  # available member intervals rather than setting limits from ensemble alone.
  for(j in seq_along(metrics)){
    a<-d[d$Metric==metrics[j],,drop=FALSE]
    isprob<-startsWith(metrics[j],"P_lt_")
    ok<-!is.na(a$BandAvailable)&a$BandAvailable==1L&is.finite(a$Estimate)
    v<-c(a$Estimate,a$Lower95[ok],a$Upper95[ok]);v<-v[is.finite(v)]
    if(isprob){ylim<-c(-.018,1.018);yt<-seq(0,1,by=.2)} else {
      ylim<-if(length(v))range(v)else c(0,1)
      if(diff(ylim)==0)ylim<-ylim+c(-.05,.05)*max(1,abs(ylim[1]))
      yt<-pretty(ylim,n=5);ylim<-range(c(ylim,yt));ylim<-ylim+c(-.015,.015)*diff(ylim)
    }
    for(k in seq_along(dat$scenarios)){
      sc<-dat$scenarios[k]
      z<-a[a$Scenario%in%c(sc,"observed","weather","station"),,drop=FALSE]
      # Equal horizontal margins align the outcome axes and family tile strips.
      graphics::par(mai=c(.30,2.02,.31,.23))
      graphics::plot(NA_real_,NA_real_,type="n",xlim=xlim,ylim=ylim,axes=FALSE,
                     xlab="",ylab="",xaxs="i",yaxs="i")
      graphics::abline(h=yt,col="#EBEBEB",lwd=.65)
      graphics::axis(1,at=ticks,labels=if(j==3L)ticks else FALSE,cex.axis=.94)
      graphics::axis(2,at=yt,las=1,cex.axis=.94)
      graphics::box(bty="l",col="#383838",lwd=.7)
      if(k==1L)graphics::mtext(labels[j],side=2,line=3.0,cex=.97)
      graphics::mtext(paste0("(",letters[2L*(j-1L)+k],")"),3,line=.4,adj=0,font=2,cex=.91)
      if(j==1L)graphics::mtext(if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5",3,line=.4,font=2,cex=1.04)
      # Render all member ribbons first, then the ensemble and reference
      # ribbons. Draw all central traces after all fills.
      for(phase in c("bands","lines")){
        isline<-phase=="lines"
        if(isline)for(i in seq_along(dat$timeline))
          graphics::abline(v=unname(dat$timeline[i]),col=dates$Colour[i],
            lty=dates$Lty[i],lwd=dates$Lwd[i])
        for(cc in c("Fixed","Changing"))for(m in dat$members){
          w<-z[z$Source=="GCM"&z$Model==m&z$Case==cc,,drop=FALSE]
          anchor_ensemble_layer(w,style$member[m],lty=if(cc=="Fixed")2 else 1,
            lwd=.75,alpha=style$member_alpha,line=isline,band=!isline,line_alpha=.68)
        }
        for(cc in c("Changing","Fixed")){
          w<-z[z$Source=="Ensemble"&z$Case==cc,,drop=FALSE]
          anchor_ensemble_layer(w,style$case[cc],lty=if(cc=="Fixed")2 else 1,
            lwd=2.0,alpha=style$ensemble_alpha[cc],line=isline,band=!isline,edge=TRUE)
        }
        # Draw observed and proxy lines last. Preserve real missing endpoint
        # years, including the missing Goat season in 1969, in lines and bands.
        for(src in c("Observed","Arrow","Weather")){
          for(cc in if(src=="Observed")"Observed"else c("Changing","Fixed")){
            w<-z[z$Source==src&z$Case==cc,,drop=FALSE]
            anchor_ensemble_layer(w,style$proxy[src],lty=if(cc=="Fixed")2 else 1,
              lwd=if(src=="Observed")1.7 else 1.25,alpha=if(src=="Observed").15 else .095,
              line=isline,band=!isline,calendar_gap=TRUE)
          }
        }
      }
    }
  }
  for(sc in dat$scenarios){
    graphics::par(mai=c(.34,2.02,.30,.23))
    anchor_ensemble_family_strip(dat$families,sc,dat$members,dat$t0,xlim,style,ticks)
  }
  anchor_ensemble_overview_legend(style,dat$fixed,dat$members,dat$timeline)
  graphics::mtext(title,3,outer=TRUE,line=.75,font=2,cex=1.24)
  invisible(path)
}

# Replot from a completed run without recomputing hydrology or bootstraps.
# Write to a separate folder: the archived manuscript book is left untouched.
anchor_replot_map <- function(results_dir){
  results_dir<-normalizePath(results_dir,mustWork=TRUE)
  data_dir<-file.path(results_dir,"Tables","Historical_validation")
  if(!file.exists(file.path(data_dir,"Ellipsoids","PNWNAmet_precipitation_source.csv")))
    stop("Saved PNWNAmet precipitation source table not found in: ",data_dir,call.=FALSE)
  options(goat.downloader_mode=FALSE)
  root<-focus_input_root()
  out<-file.path(results_dir,"Figures","Replotted_Map")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  path<-file.path(out,"01_Watershed_and_hydrograph.pdf")
  focus_map(root,data_dir,path,table_dir=file.path(out,"Map_data"))
  message("Replotted study map and monthly hydrograph: ",path)
  invisible(path)
}

anchor_replot_ensemble <- function(results_dir){
  results_dir<-normalizePath(results_dir,mustWork=TRUE)
  goat_tau_restore(results_dir)
  src<-file.path(results_dir,"Tables","Projection","Rolling_anchored_estimates.csv")
  if(!file.exists(src))stop("Completed projection score table not found: ",src,call.=FALSE)
  d<-utils::read.csv(src,stringsAsFactors=FALSE,check.names=FALSE)
  t0<-unique(d$AnchorYear[is.finite(d$AnchorYear)])
  fixed<-unique(as.character(d$Family[d$Case=="Fixed" & d$Metric=="Q50"]))
  stopifnot(length(t0)==1L,length(fixed)==1L,!is.na(fixed))
  production<-list(scores=d,anchor=list(end=t0,family=fixed))
  out<-file.path(results_dir,"Figures","Replotted_Ensemble_Figures")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  paths<-c(file.path(out,"09_Rolling_shortfall_AEP.pdf"),file.path(out,"10_Rolling_flow_quantiles.pdf"))
  anchor_plot_ensemble_overview(production,paths[1],c("P_lt_0","P_lt_2.7","P_lt_3.7"),
    c("P(Q < 0)","P(Q < 2.7)","P(Q < 3.7)"),"Five-day September low-flow annual shortfall probabilities")
  anchor_plot_ensemble_overview(production,paths[2],c("Q05","Q50","Q95"),
    c("5th percentile (m3/s)","Median (m3/s)","95th percentile (m3/s)"),"Five-day September low-flow quantiles")
  message("Replotted both figures using the saved estimates: ",out)
  invisible(paths)
}

anchor_plot_duration <- function(tables,path){
  d<-tables$duration;fc<-theory_surface_style$colours; t0<-tables$anchor$end
  paper_pdf(path,width=14,height=11,pointsize=12);on.exit(grDevices::dev.off(),add=TRUE)
  paper_panel_layout(3L,legend_height=.24,mar=c(2.4,8.2,1.7,.5))
  for(k in c(1,5,7))for(sc in c("ssp245","ssp585")){
    z<-d[d$Days==k&d$Scenario%in%c(sc,"observed","station","weather"),]
    ids<-c("WSC 08NH004","Arrow Creek","PNWNAmet",sort(unique(z$Model[z$Source=="GCM"])),"Ensemble")
    graphics::plot(NA,xlim=range(d$EndYear),ylim=c(.5,length(ids)+.5),axes=FALSE,xlab="",ylab="",main=paste(k,"day —",if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5"),cex.main=.95)
    graphics::axis(1,cex.axis=.85);graphics::axis(2,at=rev(seq_along(ids)),labels=ids,las=1,tick=FALSE,cex.axis=.78)
    graphics::abline(v=t0,lty=3,col="gray45");graphics::box(bty="l")
    for(i in seq_along(ids)){
      a<-z[z$Model==ids[i]&!is.na(z$Family),];y<-length(ids)-i+1L
      if(nrow(a))graphics::rect(a$EndYear-.48,y-.36,a$EndYear+.48,y+.36,col=fc[a$Family],border=NA)
    }
  }
  paper_legend_panel()
  graphics::legend("center",legend=names(fc),fill=fc,border=NA,horiz=TRUE,bty="n",cex=1.0)
  graphics::mtext("Distribution family chronology by low-flow metric",3,outer=TRUE,font=2,line=.75,cex=1.15)
  invisible(path)
}
anchor_plot_lmrd <- function(tables,theory,path){
  d<-tables$region; t0<-tables$anchor$end
  colors<-paper_source_colours
  fc<-theory_surface_style$colours
  paper_pdf(path,width=13,height=9.5,pointsize=12);on.exit(grDevices::dev.off(),add=TRUE)
  paper_panel_layout(2L,legend_height=.36,mar=c(3.7,3.9,2.0,1.0))
  for(ycol in c("LCV","Lkurtosis"))for(sc in c("ssp245","ssp585")){
    z<-d[d$Scenario%in%c(sc,"observed","weather","station")&d$ValidPoint,]
    good<-is.finite(z$Lskewness)&is.finite(z[[ycol]])
    xlim<-range(z$Lskewness[good]);ylim<-range(z[[ycol]][good]);if(diff(xlim)==0)xlim<-xlim+c(-.1,.1);if(diff(ylim)==0)ylim<-ylim+c(-.1,.1)
    if(ycol=="Lkurtosis"){
      r<-theory[theory$Lskew>=xlim[1]&theory$Lskew<=xlim[2],];ylim<-range(c(ylim,r$Lkurt),finite=TRUE)
    }
    graphics::plot(NA,xlim=xlim,ylim=ylim,xlab="L-skewness",ylab=if(ycol=="LCV")"L-CV"else"L-kurtosis",main=if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5",cex.main=.95)
    if(ycol=="Lkurtosis")for(f in names(fc)){
      a<-unique(theory[theory$Family==f,c("Lskew","Lkurt")]);a<-a[order(a$Lskew),];graphics::lines(a$Lskew,a$Lkurt,col=fc[f],lty=paper_family_lty[f],lwd=.85)
    }
    for(id in unique(z$Series)){
      a<-z[z$Series==id,];a<-a[order(a$EndYear),];src<-a$Source[1];col<-if(src=="GCM")grDevices::adjustcolor(focus_trace_palette[a$Model[1]],alpha.f=.45)else colors[src]
      graphics::lines(a$Lskewness,a[[ycol]],col=col,lwd=if(src=="GCM").65 else 1.65)
      if(src!="GCM")graphics::points(tail(a$Lskewness,1),tail(a[[ycol]],1),col=col,pch=16,cex=.65)
    }
    a<-z[z$Source=="Observed"&z$EndYear==t0,];graphics::points(a$Lskewness,a[[ycol]],pch=21,bg="white",col="black",cex=1.2,lwd=1.3)
  }
  paper_legend_panel()
  paper_source_legend(traces=TRUE,cex=.9)
  graphics::legend(.5,.29,legend=c(names(fc),"Observed anchor"),col=c(fc,"black"),
    lty=c(paper_family_lty[names(fc)],NA),pch=c(rep(NA,length(fc)),21),pt.bg="white",
    xjust=.5,yjust=.5,ncol=length(fc)+1L,lwd=1.2,bty="n",cex=.95)
  graphics::mtext("Production low-flow L-moment ratio trajectories",3,outer=TRUE,line=.75,font=2,cex=1.15)
  invisible(path)
}
# Held-out-only plate; the old post-gauge extrapolations are not production.
anchor_validation_l1_plot <- function(validation,path){
  a<-utils::read.csv(file.path(validation,"L1_evaluation","Historical_heldout_L1.csv"),stringsAsFactors=FALSE)
  b<-utils::read.csv(file.path(validation,"L1_evaluation","Shared_Arrow_weather_heldout_L1.csv"),stringsAsFactors=FALSE)
  st<-utils::read.csv(file.path(validation,"L1_evaluation","L1_stationary_baseline_scores.csv"),stringsAsFactors=FALSE)
  stationary<-unique(st$StationaryL1[st$Evaluation=="VIC holdout"&st$Method=="QDM"])
  stopifnot(length(stationary)==1L)
  arrow<-st[st$Evaluation=="Shared holdout"&st$Method=="QDM"&st$Model=="Arrow Creek",]
  weather<-a[a$Scenario=="weather"&a$Model=="PNWNAmet",]
  stopifnot(nrow(arrow)==1L,nrow(weather)==1L,nrow(b)==1L,
    all(c("ArrowQDMLower95","ArrowQDMUpper95","ArrowL1","MeasuredL1") %in% names(b)),
    all(c("RawArrowL1") %in% names(b)),
    all(is.finite(c(b$ArrowL1,b$RawArrowL1,b$ArrowQDMLower95,b$ArrowQDMUpper95,b$MeasuredL1,arrow$StationaryL1))),
    b$ArrowQDMLower95<=b$ArrowQDMUpper95,
    isTRUE(all.equal(arrow$PredictedL1,b$ArrowL1)),
    isTRUE(all.equal(arrow$MeasuredL1,b$MeasuredL1)))
  lim<-range(c(a$RawL1,a$QDML1,a$MeasuredL1,a$QDMLower95,a$QDMUpper95,stationary,
    b$MeasuredL1,b$RawArrowL1,b$ArrowL1,b$ArrowQDMLower95,b$ArrowQDMUpper95,arrow$StationaryL1),finite=TRUE)
  pad<-0.03*diff(lim)
  if(!is.finite(pad) || pad<=0) pad<-0.25
  lim<-lim+c(-pad,pad)
  paper_pdf(path,width=13.2,height=5.9,pointsize=11);on.exit(grDevices::dev.off(),add=TRUE)
  graphics::layout(matrix(c(1L,2L,3L,4L,4L,4L),nrow=2L,byrow=TRUE),heights=c(1,.16))
  graphics::par(mar=c(4,8.6,2.4,1),oma=c(.25,.25,2.5,.25),mgp=c(2.3,.65,0),tcl=-.2,bty="l",family=paper_font())
  panel_plot <- function(z,title){
    z<-z[order(z$Model),,drop=FALSE]
    y<-rev(seq_len(nrow(z)))
    graphics::plot(NA,xlim=lim,ylim=c(.5,nrow(z)+.5),yaxt="n",xlab=expression(L[1]~(m^3/s)),ylab="",main=title)
    graphics::axis(2,at=y,labels=z$Model,las=1,cex.axis=.78,tick=FALSE)
    graphics::abline(v=unique(z$MeasuredL1),lwd=1.5,col="black")
    graphics::abline(v=stationary,lty=2,lwd=1,col="gray50")
    graphics::segments(z$QDMLower95,y,z$QDMUpper95,y,col="#32678A",lwd=1)
    graphics::points(z$RawL1,y,pch=1,col="gray40")
    graphics::points(z$QDML1,y,pch=16,col="#32678A")
  }
  panel_plot(rbind(a[a$Scenario=="ssp245",],weather),"(a) SSP2-4.5")
  panel_plot(rbind(a[a$Scenario=="ssp585",],weather),"(b) SSP5-8.5")
  graphics::plot(NA,xlim=lim,ylim=c(.5,1.5),yaxt="n",xlab=expression(L[1]~(m^3/s)),ylab="",
    main=sprintf("(c) Proxy evaluation (%d–%d)",b$First,b$Last))
  y<-1
  graphics::axis(2,at=y,labels="Arrow Creek",las=1,cex.axis=.78,tick=FALSE)
  graphics::abline(v=b$MeasuredL1,lwd=1.5,col="black")
  graphics::abline(v=arrow$StationaryL1,lty=2,lwd=1,col="gray50")
  graphics::segments(b$ArrowQDMLower95,y,b$ArrowQDMUpper95,y,col="#32678A",lwd=1)
  graphics::points(b$RawArrowL1,y,pch=1,col="gray40")
  graphics::points(b$ArrowL1,y,pch=16,col="#32678A")
  paper_legend_panel()
  graphics::legend("center",legend=c("Measured Goat","Stationary benchmark","Raw source","QDM estimate","QDM 95% bootstrap interval"),
    col=c("black","gray50","gray40","#32678A","#32678A"),lty=c(1,2,NA,NA,1),
    pch=c(NA,NA,1,16,NA),lwd=1.3,horiz=TRUE,bty="n",cex=.95)
  graphics::mtext("Historical blocked QDM mean validation",3,outer=TRUE,line=.75,font=2,cex=1.15)
  invisible(path)
}

# Paired assessment of changing shape/family versus anchor shape/family.
# Both cases must use the same L1 and the same bootstrap replicate number.
# Never subtract the independently reported marginal confidence limits.
anchor_case_differences <- function(meta, values, settings,
                                    families=c(Fixed=NA_character_,Changing=NA_character_)) {
  stopifnot(all(c("Fixed","Changing") %in% names(values)))
  a <- as.matrix(values$Fixed)
  b <- as.matrix(values$Changing)
  stopifnot(nrow(a)==settings$B+1L, identical(dim(a),dim(b)),
            identical(colnames(a),colnames(b)),
            isTRUE(all.equal(a[,"L1"],b[,"L1"],tolerance=1e-12,
                             check.attributes=FALSE)))
  # Parameter differences are not pooled: parameter meanings can change
  # when the selected family changes. Compare probabilities, quantiles and
  # dimensionless ratio targets, which have common meanings across families.
  metrics <- intersect(c("L1",anchor_ratio_names,"P_lt_0","P_lt_2.7","P_lt_3.7",
                         "Q05","Q50","Q95"),colnames(a))
  do.call(rbind,lapply(metrics,function(metric) {
    paired <- is.finite(a[,metric]) & is.finite(b[,metric])
    delta <- rep(NA_real_,nrow(a))
    delta[paired] <- b[paired,metric]-a[paired,metric]
    q <- anchor_quantiles(delta,settings)
    boot <- delta[-1L]; boot <- boot[is.finite(boot)]
    unit <- if(startsWith(metric,"P_lt_"))"probability difference" else
      if(metric %in% c("L1","Q05","Q50","Q95"))"m3/s" else "ratio difference"
    cbind(meta,Difference="Changing minus Fixed (L1 only)",Metric=metric,Unit=unit,
      FixedFamily=unname(families["Fixed"]),ChangingFamily=unname(families["Changing"]),
      FixedEstimate=a[1L,metric],ChangingEstimate=b[1L,metric],
      as.data.frame(as.list(q)),PairedValidDraws=length(boot),
      FixedValidDraws=sum(is.finite(a[-1L,metric])),
      ChangingValidDraws=sum(is.finite(b[-1L,metric])),
      ValidFraction=length(boot)/settings$B,
      ConditionalOnValidPairs=length(boot)<settings$B,
      BootstrapFractionPositive=if(length(boot))mean(boot>0)else NA_real_,
      BootstrapFractionNegative=if(length(boot))mean(boot<0)else NA_real_,
      IntervalExcludesZero=if(q["BandAvailable"]==1L)
        q["Lower95"]>0 || q["Upper95"]<0 else NA,
      row.names=NULL)
  }))
}

# Integrity checks specific to the scientific comparison. These are structural
# identities, not a test that either scientific model is preferred by the data.
anchor_check_case_differences <- function(tables) {
  d <- tables$differences
  stopifnot(is.data.frame(d),nrow(d)>0L,
            all(d$PairedValidDraws<=d$FixedValidDraws),
            all(d$PairedValidDraws<=d$ChangingValidDraws),
            all(d$PairedValidDraws<=d$RequestedDraws))
  zero <- d$Metric=="L1" | d$EndYear==tables$anchor$end
  z <- unlist(d[zero,c("Estimate","Lower95","Upper95")],use.names=FALSE)
  stopifnot(all(abs(z[is.finite(z)])<1e-10))
  invisible(TRUE)
}

# Two pages: shortfall probability differences, then flow-quantile differences.
# AEP differences are displayed in percentage points (the CSV stores the raw
# probability difference); flow quantiles remain in m3/s. Model-level traces
# are thin; source/ensemble uncertainty is from the paired replicate differences.
anchor_plot_case_differences <- function(tables,path,mode="overview") {
  d <- tables$differences
  stopifnot(nrow(d)>0L,mode %in% c("overview","member"))
  scs <- c("ssp245","ssp585")
  models <- sort(unique(d$Model[d$Source=="GCM"]))
  colors <- c(Ensemble="#32678A",Weather="#AE6D31",Arrow="#8060A0")
  pages <- list(
    list(metrics=c("P_lt_0","P_lt_2.7","P_lt_3.7"),
         labels=c("Delta P(Q < 0) (pp)",
                  "Delta P(Q < 2.7) (pp)",
                  "Delta P(Q < 3.7) (pp)"),
         title="Effect of changing shape and family on shortfall probability",factor=100),
    list(metrics=c("Q05","Q50","Q95"),
         labels=c("Delta 5th percentile (m3/s)",
                  "Delta median (m3/s)",
                  "Delta 95th percentile (m3/s)"),
         title="Effect of changing shape and family on low-flow quantiles",factor=1))
  groups <- if(mode=="member")as.list(models)else list(NULL)
  paper_pdf(path,width=14,height=11,pointsize=11)
  on.exit(grDevices::dev.off(),add=TRUE)
  for(g in groups)for(page in pages) {
    paper_panel_layout(3L,legend_height=.4,mar=c(2.4,5.0,2.0,1.0))
    graphics::par(mgp=c(3.1,.65,0))
    for(j in seq_along(page$metrics))for(sc in scs) {
      z <- d[d$Metric==page$metrics[j] & d$Scenario %in% c(scs,"station","weather"),,drop=FALSE]
      if(mode=="member") {
        z <- z[z$Source!="GCM"|z$Model==g,,drop=FALSE]
      } else {
        z <- z[z$Source!="GCM",,drop=FALSE]
      }
      z[c("Estimate","Lower95","Upper95")] <- z[c("Estimate","Lower95","Upper95")]*page$factor
      # The two scenarios share a y-axis range for each metric.
      band_rows <- z$Source!="GCM" | mode=="member"
      values <- c(0,z$Estimate,z$Lower95[band_rows & z$BandAvailable==1L],
                  z$Upper95[band_rows & z$BandAvailable==1L])
      z <- z[z$Scenario %in% c(sc,"station","weather"),,drop=FALSE]
      values <- values[is.finite(values)]
      extent <- if(length(values))max(abs(values))else 0
      if(!is.finite(extent)||extent==0)extent <- if(page$factor==100)1 else .1
      graphics::plot(NA,xlim=range(d$EndYear),ylim=c(-1,1)*extent*1.07,
        xlab="",ylab=page$labels[j],
        main=paste0("(",letters[(j-1L)*2L+match(sc,scs)],") ",
                    if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5"),cex.main=.94)
      graphics::abline(h=0,col="gray35",lty=2,lwd=.9)
      graphics::abline(v=tables$anchor$end,col="gray55",lty=3)
      for(model in models) {
        a <- z[z$Source=="GCM"&z$Model==model,,drop=FALSE]
        if(nrow(a))anchor_plot_series(a,focus_trace_palette[model],
          lwd=if(mode=="member")1.2 else .65,band=mode=="member",alpha=.12)
      }
      for(src in c("Arrow","Weather","Ensemble")) {
        a <- z[z$Source==src,,drop=FALSE]
        if(nrow(a))anchor_plot_series(a,colors[src],lwd=if(src=="Ensemble")1.6 else 1.2,
                                     band=TRUE,alpha=.12)
      }
    }
    paper_legend_panel()
    paper_source_legend(observed=FALSE,member=if(mode=="member")g else NULL)
    graphics::legend(.5,.29,legend=c("Changing minus fixed","95% paired bootstrap interval","Zero difference","Observed anchor"),
      col=c("gray25","#B5C6D3","gray35","gray55"),lty=c(1,NA,2,3),pch=c(NA,15,NA,NA),
      pt.cex=2,lwd=1.4,xjust=.5,yjust=.5,ncol=4L,bty="n",cex=.95)
    graphics::mtext(paste(page$title,if(mode=="member")paste("—",g)else""),
                    3,outer=TRUE,line=.75,font=2,cex=1.15)
  }
  invisible(path)
}

anchor_comparison_method_lines <- function() c(
  "FULLY CHANGING DISTRIBUTION VERSUS L1-ONLY CHANGE",
  "Both options share the identical QDM-derived L1 in each source/window and each bootstrap replicate.",
  "Fixed (L1-only): the final observed calibration-sized family and unit-mean fitted distribution are retained. Location and scale in discharge units are multiplied by the changing L1; dimensionless shape and family do not evolve.",
  "Changing: current precipitation-transferred L-moment ratios and admissibility-conditional joint covariance rank theoretical families after the anchor; distribution parameters are fitted anew with the same changing L1. Bootstrap draws reselect the family using the fixed endpoint metric. Only admissibility-conditional ratio covariance is used.",
  "At the observed anchor the point-selected family is shared and held in both cases, including bootstrap draws, so the two options coincide exactly there. Anchor parameter uncertainty is included in both options.",
  "The transferred L-kurtosis informs closest-family selection; the selected three-parameter distribution is fitted from L1, L2 and L3. A generic transferred ratio triplet need not lie exactly on any theoretical family curve.",
  "Fitted parameter slots differ by family: PE3 uses mean, standard deviation and skew; GEV/GLO/GNO/GPA use their lmomco location, scale and shape parameterizations. Parameter intervals condition on the point-selected family; cross-family parameter-slot differences are not pooled as a scientific outcome. Common probability and quantile outcomes retain all valid selected families.",
  "Rolling_anchored_case_differences.csv subtracts Fixed from Changing within the same bootstrap replicate before computing percentile limits. This preserves the shared L1 and anchor covariance; it is not subtraction of independent marginal limits.",
  "Probability differences are stored on the probability scale and shown in percentage points. Quantile differences are in m3/s. Positive shortfall differences indicate greater shortfall probability under the fully changing option.",
  "Differences use draws on which both fits are valid; paired successful counts, each option's successful counts and conditionality are exported. Fewer than 400 valid pairs suppress figure bands. The pointwise intervals do not provide a simultaneous test across all overlapping windows.",
  "The fraction of paired bootstrap differences above zero is descriptive resampling evidence, not a posterior probability or a calibrated multiple-window significance test.")


# Automatic, model-neutral production screen. All archived GCMs remain in
# historical evaluation. Only central five-day transferred ratio targets are
# screened; bootstrap failures and held-out L1 errors are not selection criteria.
# ============================================================================
# Model admissibility and ensemble reference diagnostics
# ============================================================================
goat_screen_projection_models <- function(anchor_data=NULL, out_dir, centres=NULL) {
  archived <- goat_archive_models()
  scenarios <- c("ssp245","ssp585")
  ratios <- c("LCV","Lskewness","Lkurtosis")
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  if(!length(archived) || anyNA(archived) || anyDuplicated(archived))
    stop("The archived model roster is undefined or duplicated.")

  # Fail explicitly on an incomplete scoring domain. An untested source or
  # missing window must never be mistaken for a model that passed the screen.
  check_roster <- function(d) {
    stopifnot(all(c("Model","Scenario") %in% names(d)))
    keys <- unique(d[c("Model","Scenario")])
    if(anyNA(keys) || !setequal(as.character(keys$Model),archived) ||
       !setequal(as.character(keys$Scenario),scenarios) ||
       nrow(keys)!=length(archived)*length(scenarios) ||
       any(table(factor(keys$Model,levels=archived),
                 factor(keys$Scenario,levels=scenarios))!=1L))
      stop("Cannot screen an incomplete archived model/scenario roster.")
    invisible(TRUE)
  }
  if(is.null(centres)) {
    if(is.null(anchor_data))stop("Projection screening requires archived anchor inputs or raw central ratios.")
    z <- anchor_data; ay <- as.integer(z$years); t0 <- as.integer(z$end)
    if(length(ay)!=goat_window_size() || anyNA(ay) || anyDuplicated(ay) || max(ay)!=t0)
      stop("Projection screening requires the final calibration-sized observed anchor ledger.")
    sources <- Filter(function(s)identical(s$Source,"GCM"),z$sources)
    if(!length(sources))stop("No archived GCMs available for the production screen.")
    keys <- do.call(rbind,lapply(sources,function(s)
      data.frame(Series=s$Series,Model=s$Model,Scenario=s$Scenario,stringsAsFactors=FALSE)))
    check_roster(keys)
    if(anyDuplicated(keys$Series) || anyDuplicated(keys[c("Model","Scenario")]))
      stop("More than one archived source exists for a model/scenario in the production screen.")
    base <- anchor_lmom(matrix(z$obs$Min5[match(ay,z$obs$Year)],nrow=1L))$tau[1L,]
    centres <- do.call(rbind,lapply(sources,function(s) {
      if(!length(s$ends) || anyNA(s$ends) || anyDuplicated(s$ends))
        stop("Undefined or duplicate projection endpoints for ",s$Series)
      reference <- anchor_lmom(matrix(anchor_get(s$precip,s$py),nrow=1L))$tau[1L,]
      do.call(rbind,lapply(sort(s$ends),function(e) {
        years <- anchor_window(s$py,s$future_p,e)
        current <- anchor_lmom(matrix(anchor_get(s$precip,years),nrow=1L))$tau[1L,]
        delta <- current-reference
        delta[!is.finite(delta)] <- NA_real_
        # Match the production central-point convention at the shared anchor.
        if(e==t0)delta[] <- 0
        beta <- goat_tau_beta(5L)
        target <- base+beta*delta
        data.frame(Series=s$Series,Model=s$Model,Scenario=s$Scenario,Source="GCM",
          Days=5L,EndYear=as.integer(e),AnchorYear=t0,
          PrecipStart=min(years),PrecipN=length(years),PrecipYears=anchor_years(years),
          PrecipFitN=length(s$py),PrecipFitYears=anchor_years(s$py),
          LCV=unname(target[1]),Lskewness=unname(target[2]),Lkurtosis=unname(target[3]),
          AnchorLCV=unname(base[1]),AnchorLskewness=unname(base[2]),AnchorLkurtosis=unname(base[3]),
          SourceReferenceLCV=unname(reference[1]),SourceReferenceLskewness=unname(reference[2]),
          SourceReferenceLkurtosis=unname(reference[3]),
          SourceTargetLCV=unname(current[1]),SourceTargetLskewness=unname(current[2]),
          SourceTargetLkurtosis=unname(current[3]),
          PrecipChangeLCV=unname(delta[1]),PrecipChangeLskewness=unname(delta[2]),
          PrecipChangeLkurtosis=unname(delta[3]),
          CoefficientLCV=unname(beta[1]),CoefficientLskewness=unname(beta[2]),
          CoefficientLkurtosis=unname(beta[3]),Transfer="Regularized anchored difference",stringsAsFactors=FALSE)
      }))
    }))
  } else {
    if(is.character(centres) && length(centres)==1L)
      centres <- utils::read.csv(centres,stringsAsFactors=FALSE)
    if(!is.data.frame(centres))stop("Expected a table of raw central projection ratios.")
    if("Source" %in% names(centres))centres <- centres[which(centres$Source=="GCM"),,drop=FALSE]
    if("Days" %in% names(centres))centres <- centres[which(centres$Days==5L),,drop=FALSE]
    if(!all(c("Model","Scenario","EndYear","AnchorYear",ratios) %in% names(centres)))
      stop("Raw screening centres are missing model identity, endpoints, anchor or ratio columns.")
    centres <- centres[which(centres$Scenario %in% scenarios),,drop=FALSE]
    if(!"Series" %in% names(centres))centres$Series <- paste(centres$Model,centres$Scenario)
    centres$Source <- "GCM"; centres$Days <- 5L
  }
  check_roster(centres)
  if(anyNA(centres[c("Series","Model","Scenario","EndYear","AnchorYear")]) ||
     anyDuplicated(centres[c("Model","Scenario","EndYear")]) ||
     any(centres$EndYear!=as.integer(centres$EndYear)) ||
     any(centres$AnchorYear!=as.integer(centres$AnchorYear)) ||
     length(unique(centres$AnchorYear))!=1L)
    stop("Missing or inconsistent identity/endpoint values in the production screen.")
  t0 <- as.integer(unique(centres$AnchorYear))
  if(any(centres$EndYear<t0))stop("A production-screen endpoint precedes the observed anchor.")
  expected_years <- seq.int(t0,max(centres$EndYear))
  group_key <- paste(centres$Model,centres$Scenario,sep="|")
  groups <- split(seq_len(nrow(centres)),group_key)
  complete <- vapply(groups,function(i)
    identical(sort(as.integer(centres$EndYear[i])),as.integer(expected_years)) &&
      length(unique(centres$Series[i]))==1L,logical(1))
  if(any(!complete)) {
    stop("Cannot screen incomplete or inconsistent projection endpoint coverage: ",
      paste(names(groups)[!complete],collapse=", "),
      ". Every archived run must have all endpoints ",min(expected_years),"-",max(expected_years),".")
  }
  centres <- centres[order(match(centres$Model,archived),match(centres$Scenario,scenarios),centres$EndYear),,drop=FALSE]
  rownames(centres) <- NULL
  # This helper is authoritative. Do not add a bound tolerance, clip ratios,
  # use family proximity as a failure criterion or inspect bootstrap outcomes.
  centres <- lm_ratio_audit(centres,ratios)
  codes <- c(UNDEFINED_RATIO="Undefined L-moment ratio",
    LCV_OUTSIDE_OPEN_UNIT_INTERVAL="L-CV outside (0,1)",
    LSKEWNESS_OUTSIDE_OPEN_UNIT_INTERVAL="L-skewness outside (-1,1)",
    LSKEWNESS_BELOW_LCV_BOUND="L-skewness below nonnegative L-CV bound",
    LKURTOSIS_AT_OR_ABOVE_ONE="L-kurtosis >= 1",
    LKURTOSIS_BELOW_SKEWNESS_BOUND="L-kurtosis below L-skewness bound")
  issue_codes <- function(issue) {
    if(!nzchar(issue))return("")
    parts <- strsplit(issue,"; ",fixed=TRUE)[[1L]]
    i <- match(parts,unname(codes))
    if(anyNA(i))stop("Unrecognized L-moment screening reason: ",paste(parts[is.na(i)],collapse="; "))
    paste(names(codes)[i],collapse="; ")
  }
  centres$FailureReasonCodes <- vapply(centres$LMRatioIssue,issue_codes,character(1))
  centres$SkewnessLowerBound <- 2*centres$LCV-1
  centres$SkewnessBoundMargin <- centres$Lskewness-centres$SkewnessLowerBound
  centres$KurtosisLowerBound <- (5*centres$Lskewness^2-1)/4
  centres$KurtosisBoundMargin <- centres$Lkurtosis-centres$KurtosisLowerBound
  year_ranges <- function(y) {
    y <- sort(unique(as.integer(y)))
    if(!length(y))return("")
    blocks <- split(y,cumsum(c(TRUE,diff(y)!=1L)))
    paste(vapply(blocks,function(v)if(length(v)==1L)as.character(v)else
      paste0(min(v),"-",max(v)),character(1)),collapse="; ")
  }
  combined <- function(x) {
    x <- x[nzchar(x)]
    if(!length(x))return("")
    paste(unique(unlist(strsplit(x,"; ",fixed=TRUE),use.names=FALSE)),collapse="; ")
  }
  summary <- do.call(rbind,lapply(archived,function(model)do.call(rbind,lapply(scenarios,function(sc) {
    a <- centres[centres$Model==model & centres$Scenario==sc,,drop=FALSE]
    bad <- !a$ValidLMRatios
    data.frame(Model=model,Scenario=sc,Series=a$Series[1L],Days=5L,
      AnchorYear=t0,FirstEndpoint=min(a$EndYear),LastEndpoint=max(a$EndYear),
      ExpectedWindows=length(expected_years),Windows=nrow(a),
      ValidWindows=sum(!bad),InvalidWindows=sum(bad),
      PassedThisScenario=!any(bad),InvalidEndingYears=year_ranges(a$EndYear[bad]),
      ReasonCodes=combined(a$FailureReasonCodes[bad]),Reasons=combined(a$LMRatioIssue[bad]),
      stringsAsFactors=FALSE)
  }))))
  passed <- vapply(archived,function(model)all(summary$PassedThisScenario[summary$Model==model]),logical(1))
  retained <- archived[passed]; excluded <- archived[!passed]
  count <- length(retained)
  membership <- do.call(rbind,lapply(archived,function(model) {
    a <- summary[summary$Model==model,,drop=FALSE]
    failed <- a[!a$PassedThisScenario,,drop=FALSE]
    include <- model %in% retained
    data.frame(Model=model,Included=include,IncludedInProduction=include,
      Scenarios=paste(scenarios,collapse="; "),
      Decision=if(include)"PASS"else"FAIL",
      WeightPerScenario=if(include && count>0L)1/count else 0,
      ScreenedWindows=sum(a$Windows),InvalidWindows=sum(a$InvalidWindows),
      TriggerScenarios=paste(failed$Scenario,collapse="; "),
      InvalidEndingYears=if(nrow(failed))paste(paste0(failed$Scenario,": ",failed$InvalidEndingYears),collapse=" | ")else"",
      ReasonCodes=combined(failed$ReasonCodes),Reasons=combined(failed$Reasons),
      stringsAsFactors=FALSE)
  }))
  centres$IncludedInProduction <- centres$Model %in% retained
  summary$IncludedInProduction <- summary$Model %in% retained
  summary$WeightPerScenario <- membership$WeightPerScenario[match(summary$Model,membership$Model)]
  status <- if(count)"OK"else"NO_RETAINED_MODELS"
  write <- function(x,name)utils::write.csv(x,file.path(out_dir,name),row.names=FALSE,na="")
  write(membership,"Model_membership.csv")
  write(summary,"Model_screen_summary.csv")
  write(centres,"Model_screen_windows.csv")
  write(centres[!centres$ValidLMRatios,,drop=FALSE],"Model_screen_failures.csv")
  write(data.frame(Status=status,ArchivedModels=length(archived),RetainedModels=count,
    ExcludedModels=length(excluded),Scenarios=length(scenarios),Days=5L,
    AnchorYear=t0,FirstEndpoint=min(expected_years),LastEndpoint=max(expected_years),
    ExpectedWindowsPerScenario=length(expected_years)),"Model_screen_status.csv")
  writeLines(c("AUTOMATIC PRODUCTION MODEL SCREEN",
    "Every archived model remains in historical performance evaluation. This gate applies to subsequent production projections only.",
    "For every original GCM and both SSP scenarios, recompute the central five-day transported L-CV, L-skewness and L-kurtosis at every anchored projection endpoint.",
    "Use the same calibration-sized observed anchor, precipitation reference/target ledgers, selected regularized coefficient and anchored-difference formula as anchor_run. At the observed anchor the precipitation-ratio change is exactly zero.",
    "The lm_ratio_issue() function is the sole ratio-validity rule. Necessary nonnegative-population constraints include L-skewness >= 2*L-CV - 1 and the general L-skewness/L-kurtosis bound, with tolerance 1e-12 on those lower bounds. Raw finite target ratios are retained; no clipping, epsilon floor or fallback family is used.",
    "If any central target fails in either scenario, exclude that entire model from both SSP production ensembles. Every surviving model receives equal weight 1/M. No model name is privileged.",
    "The original archived model/scenario roster and complete shared projection-endpoint calendar are required. An incomplete scoring domain is an explicit input error; an untested model cannot silently pass.",
    "Bootstrap draw failure, historical held-out L1 rank and proximity to a particular candidate family curve are not screening criteria. Bootstrap uncertainty is calculated only after this central-target gate.",
    "This is a framework-specific admissibility screen applied across the full projection horizon, not independent historical skill validation or a finding about general climate-model quality.",
    paste0("Models retained: ",if(count)paste(retained,collapse="; ")else"none"),
    paste0("Models excluded: ",if(length(excluded))paste(excluded,collapse="; ")else"none"),
    paste0("Status: ",status)),file.path(out_dir,"Model_screen_methods.txt"))
  message("Automatic production ratio screen: ",count,"/",length(archived)," archived models retained; ",length(excluded)," excluded under both SSPs.")
  list(retained=retained,excluded=excluded,summary=summary,windows=centres,
       membership=membership,status=status)
}


# Automatic projection-screen evidence. Historical evaluation retains every
# archived model. Production rejection is determined from central five-day
# September target ratios; L1 ranks and bootstrap failures do not select models.
exclusion_ratio_diagnostics <- function(anchor_data=NULL, theory, out_dir,
                                        pdf, png=NULL, centres=NULL,screen=NULL) {
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  ratios<-c("LCV","Lskewness","Lkurtosis")
  if(!is.null(screen)) {
    if(!all(c("excluded","windows")%in%names(screen)))stop("Malformed automatic-screen result")
    centres<-screen$windows
  }
  if(is.null(centres)) {
    if(is.null(anchor_data))stop("Diagnostics require archived anchor inputs or audited ratio centres")
    z<-anchor_data;ay<-z$years;t0<-z$end
    base<-anchor_lmom(matrix(z$obs$Min5[match(ay,z$obs$Year)],nrow=1L))$tau[1L,]
    sources<-Filter(function(s)s$Source=="GCM",z$sources)
    centres<-do.call(rbind,lapply(sources,function(s){
      ref<-anchor_lmom(matrix(anchor_get(s$precip,s$py),nrow=1L))$tau[1L,]
      do.call(rbind,lapply(s$ends,function(e){
        py<-anchor_window(s$py,s$future_p,e)
        pt<-anchor_lmom(matrix(anchor_get(s$precip,py),nrow=1L))$tau[1L,]
        factor<-pt/ref;factor[!is.finite(factor)]<-NA_real_
        tau<-if(e==t0)base else base*factor
        data.frame(Series=s$Series,Model=s$Model,Scenario=s$Scenario,Source=s$Source,
          EndYear=e,AnchorYear=t0,PrecipN=length(py),PrecipYears=anchor_years(py),
          LCV=unname(tau[1]),Lskewness=unname(tau[2]),Lkurtosis=unname(tau[3]),
          stringsAsFactors=FALSE)
      }))
    }))
  }
  if(is.character(centres)&&length(centres)==1L)centres<-utils::read.csv(centres,stringsAsFactors=FALSE)
  required<-c("Model","Scenario","EndYear","AnchorYear",ratios)
  if(!all(required%in%names(centres)))stop("Missing five-day ratio-screen columns: ",paste(setdiff(required,names(centres)),collapse=", "))
  if("Source"%in%names(centres))centres<-centres[centres$Source=="GCM",,drop=FALSE]
  centres<-centres[centres$Scenario%in%c("ssp245","ssp585"),,drop=FALSE]
  if(!nrow(centres)||anyDuplicated(centres[c("Model","Scenario","EndYear")]))stop("Empty or duplicate archived five-day targets")
  centres<-centres[order(centres$Model,centres$Scenario,centres$EndYear),,drop=FALSE]
  centres<-lm_ratio_audit(centres,ratios)
  if(!is.null(screen))excluded<-as.character(screen$excluded)else
    excluded<-sort(unique(as.character(centres$Model[!centres$ValidLMRatios])))
  if(any(!excluded%in%centres$Model))stop("Screen rejects a model absent from its diagnostic windows")
  centres$KurtosisLowerBound<-(5*centres$Lskewness^2-1)/4
  centres$KurtosisBoundMargin<-centres$Lkurtosis-centres$KurtosisLowerBound
  centres$IncludedInProduction<-!(centres$Model%in%excluded)
  ranges<-function(y){
    y<-sort(unique(as.integer(y)));if(!length(y))return("")
    blocks<-split(y,cumsum(c(TRUE,diff(y)!=1L)))
    paste(vapply(blocks,function(v)if(length(v)==1L)as.character(v)else paste0(min(v),"-",max(v)),character(1)),collapse="; ")
  }
  groups<-split(centres,paste(centres$Model,centres$Scenario,sep=" / "))
  summary<-do.call(rbind,lapply(groups,function(a){
    bad<-!a$ValidLMRatios
    data.frame(Model=a$Model[1],Scenario=a$Scenario[1],Windows=nrow(a),
      InvalidWindows=sum(bad),InvalidPct=100*mean(bad),InvalidEndingYears=ranges(a$EndYear[bad]),
      BelowKurtosisBound=sum(is.finite(a$KurtosisBoundMargin)&a$KurtosisBoundMargin< -1e-12),
      MinimumKurtosisBoundMargin=if(any(is.finite(a$KurtosisBoundMargin)))min(a$KurtosisBoundMargin,na.rm=TRUE)else NA_real_,
      IncludedInProduction=a$IncludedInProduction[1],stringsAsFactors=FALSE)
  }))
  utils::write.csv(centres,file.path(out_dir,"Archived_GCM_ratio_bounds.csv"),row.names=FALSE,na="")
  utils::write.csv(summary,file.path(out_dir,"Archived_GCM_invalid_window_summary.csv"),row.names=FALSE,na="")
  utils::write.csv(centres[centres$Model%in%excluded,,drop=FALSE],file.path(out_dir,"Automatically_excluded_ratio_bounds.csv"),row.names=FALSE,na="")
  utils::write.csv(centres[!centres$ValidLMRatios,,drop=FALSE],file.path(out_dir,"Automatically_failed_ratio_windows.csv"),row.names=FALSE,na="")
  if(!all(c("Family","Lskew","Lkurt")%in%names(theory)))stop("Missing theoretical curve columns")
  families<-names(theory_surface_style$colours);fc<-theory_surface_style$colours
  if(!all(families%in%theory$Family))stop("Every diagnostic must retain all five theoretical family curves")
  scenario_label<-function(sc)if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5"
  draw<-function(model=NULL){
    if(is.null(model)) {
      graphics::par(mfrow=c(1,1),mar=c(2,2,2,2),oma=rep(0,4),family=paper_font())
      graphics::plot.new()
      graphics::text(.5,.68,"All archived models passed the projection admissibility screen",font=2,cex=1.25)
      graphics::text(.5,.53,sprintf("%d models; both SSP scenarios; %d central five-day target windows checked.",length(unique(centres$Model)),nrow(centres)),cex=1)
      graphics::text(.5,.42,"No model was removed from the production ensemble.",cex=1)
      graphics::text(.5,.28,"The screen uses population admissibility of the transported L-moment ratios.\nHistorical L1 performance and bootstrap fit failures do not determine the roster.",cex=.9)
      return(invisible(NULL))
    }
    selected<-centres[centres$Model==model,,drop=FALSE]
    if(!setequal(unique(selected$Scenario),c("ssp245","ssp585")))stop("Rejected model is missing a scenario in the diagnostic")
    good<-is.finite(selected$Lskewness)&is.finite(selected$Lkurtosis)
    xr<-range(c(-.10,.65,selected$Lskewness[good]));xr<-xr+c(-1,1)*max(.035,diff(xr)*.04)
    visible<-theory$Lskew>=xr[1]&theory$Lskew<=xr[2]&is.finite(theory$Lkurt)
    boundary_x<-seq(max(-1,xr[1]),min(1,xr[2]),length.out=1001L)
    boundary_y<-(5*boundary_x^2-1)/4
    yr<-range(c(-.05,selected$Lkurtosis[good],theory$Lkurt[visible],boundary_y),finite=TRUE)
    yr<-yr+c(-1,1)*max(.025,diff(yr)*.035)
    paper_panel_layout(1L,legend_height=.22,mar=c(3.6,4,2.5,1.1))
    for(sc in c("ssp245","ssp585")){
      a<-selected[selected$Scenario==sc,];a<-a[order(a$EndYear),]
      graphics::plot(NA,xlim=xr,ylim=yr,xlab="L-skewness",ylab="L-kurtosis",
        main=sprintf("(%s) %s: %d / %d inadmissible windows",if(sc=="ssp245")"a"else"b",scenario_label(sc),sum(!a$ValidLMRatios),nrow(a)),cex.main=.95)
      graphics::polygon(c(boundary_x,rev(boundary_x)),c(boundary_y,rep(yr[1],length(boundary_x))),col="gray94",border=NA)
      if(xr[1]< -1)graphics::rect(xr[1],yr[1],-1,yr[2],col="gray94",border=NA)
      if(xr[2]>1)graphics::rect(1,yr[1],xr[2],yr[2],col="gray94",border=NA)
      if(yr[2]>1)graphics::rect(xr[1],1,xr[2],yr[2],col="gray94",border=NA)
      graphics::lines(boundary_x,boundary_y,col="gray25",lty=2,lwd=1.3)
      for(f in families){
        v<-unique(theory[theory$Family==f,c("Lskew","Lkurt")]);v<-v[order(v$Lskew),]
        graphics::lines(v$Lskew,v$Lkurt,col=fc[f],lty=paper_family_lty[f],lwd=1)
      }
      graphics::lines(a$Lskewness,a$Lkurtosis,col="gray55",lwd=.75)
      ok<-a$ValidLMRatios
      graphics::points(a$Lskewness[ok],a$Lkurtosis[ok],pch=16,col="#32678A",cex=.53)
      graphics::points(a$Lskewness[!ok],a$Lkurtosis[!ok],pch=4,col="#AD3632",cex=.85,lwd=1.15)
      anchor<-which(a$EndYear==a$AnchorYear)
      if(length(anchor))graphics::points(a$Lskewness[anchor],a$Lkurtosis[anchor],pch=21,bg="white",col="black",cex=1.15,lwd=1.25)
      finite<-which(is.finite(a$Lskewness)&is.finite(a$Lkurtosis))
      if(length(finite)) {
        last<-tail(finite,1L)
        graphics::points(a$Lskewness[last],a$Lkurtosis[last],pch=22,col="black",bg="white",cex=.8)
        graphics::text(a$Lskewness[last],a$Lkurtosis[last],labels=a$EndYear[last],pos=3,cex=.72,offset=.5)
      }
      bad<-which(!ok&is.finite(a$KurtosisBoundMargin))
      if(length(bad)){
        worst<-bad[which.min(a$KurtosisBoundMargin[bad])]
        graphics::text(a$Lskewness[worst],a$Lkurtosis[worst],labels=a$EndYear[worst],pos=4,cex=.73,col="#AD3632",offset=.45)
      }
      missing<-sum(!is.finite(a$Lskewness)|!is.finite(a$Lkurtosis))
      if(missing)graphics::mtext(sprintf("%d undefined ratio pairs recorded in the audit CSV",missing),side=3,line=.25,cex=.7,col="#AD3632")
    }
    paper_legend_panel()
    graphics::legend(.5,.76,legend=c(families,"Population lower bound"),
      col=c(unname(fc),"gray25"),lty=c(unname(paper_family_lty[families]),2),
      lwd=1.1,xjust=.5,yjust=.5,ncol=6,bty="n",cex=.96)
    graphics::legend(.5,.28,legend=c("Admissible ratios","Inadmissible ratios","Observed anchor","Last endpoint","Inadmissible region"),
      col=c("#32678A","#AD3632","black","black","gray80"),pch=c(16,4,21,22,15),pt.bg="white",
      pt.cex=1.3,xjust=.5,yjust=.5,ncol=5,bty="n",cex=.93)
    graphics::mtext(paste(model,"— automatic projection-screen failure"),3,outer=TRUE,line=.75,font=2,cex=1.15)
  }
  pages<-if(length(excluded))as.list(excluded)else list(NULL)
  paper_export(function()for(model in pages)draw(model),pdf,NULL,width=13.8,height=8.3)
  png_files<-character()
  if(!is.null(png))for(i in seq_along(pages)) {
    name<-if(i==1L)png else paste0(sub("[.]png$","",png,ignore.case=TRUE),"_",gsub("[^A-Za-z0-9_-]","_",pages[[i]]),".png")
    paper_export(function()draw(pages[[i]]),NULL,name,width=13.8,height=8.3)
    png_files<-c(png_files,name)
  }
  notes<-c("AUTOMATIC PROJECTION ADMISSIBILITY DIAGNOSTIC",
    "All archived models remain in historical evaluation before this production screen.",
    "The production screen checks central five-day September L-moment ratio targets under both scenarios from the common observed anchor.",
    "Targets are not clipped. Failure in either scenario rejects that model from both production scenarios.",
    "Historical L1 ranks and bootstrap fit failures do not determine which models pass this screen.",
    if(length(excluded))paste("Automatically excluded models:",paste(excluded,collapse=", "))else"No models excluded.",
    vapply(which(summary$Model%in%excluded),function(i)sprintf("%s %s: %d of %d central targets invalid; ending years: %s.",summary$Model[i],summary$Scenario[i],summary$InvalidWindows[i],summary$Windows[i],if(nzchar(summary$InvalidEndingYears[i]))summary$InvalidEndingYears[i]else"none"),character(1)))
  writeLines(notes,file.path(out_dir,"Automatic_exclusion_methods.txt"))
  invisible(list(centres=centres,summary=summary,excluded=excluded,figures=data.frame(Page=seq_along(pages),Model=if(length(excluded))excluded else "All pass",PNG=if(length(png_files))png_files else NA_character_)))
}

exclusion_l1_ranking <- function(heldout,out_dir,pdf,png=NULL,excluded_models=goat_excluded_models()) {
  if(is.character(heldout)&&length(heldout)==1L)heldout<-utils::read.csv(heldout,stringsAsFactors=FALSE)
  required<-c("Series","Model","Scenario","TrainingYears","TestYears","MeasuredL1","RawBiasPct","QDMBiasPct")
  if(!all(required%in%names(heldout)))stop("Ranking requires the complete historical held-out L1 table")
  a<-heldout[heldout$Scenario%in%c("ssp245","ssp585"),,drop=FALSE]
  if(anyDuplicated(a[c("Model","Scenario")]))stop("Duplicate model/scenario L1 results")
  goat_assert_members(a,expected=goat_archive_models())
  if(length(unique(a$TrainingYears))!=1L||length(unique(a$TestYears))!=1L||length(unique(a$MeasuredL1))!=1L)
    stop("Every L1 ranking must compare the same calibration/test ledgers and observed mean")
  if(any(!is.finite(a$QDMBiasPct))||any(!is.finite(a$RawBiasPct)))stop("Nonfinite L1 bias cannot be ranked")
  excluded_models<-unique(as.character(excluded_models))
  if(any(!excluded_models%in%goat_archive_models()))stop("Unknown excluded model in L1 diagnostic")
  a$RawAbsBiasPct<-abs(a$RawBiasPct);a$QDMAbsBiasPct<-abs(a$QDMBiasPct)
  a$RawWorstRank<-NA_integer_;a$QDMWorstRank<-NA_integer_;a$QDMWorstTied<-FALSE
  for(sc in c("ssp245","ssp585")){
    i<-which(a$Scenario==sc)
    a$RawWorstRank[i]<-rank(-a$RawAbsBiasPct[i],ties.method="min")
    a$QDMWorstRank[i]<-rank(-a$QDMAbsBiasPct[i],ties.method="min")
    a$QDMWorstTied[i]<-sum(a$QDMWorstRank[i]==1L)>1L
  }
  a$IncludedInProduction<-!(a$Model%in%excluded_models)
  a<-a[order(a$Scenario,a$QDMWorstRank,a$Model),,drop=FALSE]
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(heldout,file.path(out_dir,"Historical_heldout_L1_all_archived_models.csv"),row.names=FALSE)
  utils::write.csv(a,file.path(out_dir,"Historical_heldout_L1_rankings.csv"),row.names=FALSE)
  rejected<-a[a$Model%in%excluded_models,,drop=FALSE]
  M<-length(goat_archive_models())
  verdict<-if(nrow(rejected))vapply(seq_len(nrow(rejected)),function(i){
    m<-rejected[i,]
    status<-if(m$QDMWorstRank==1L)if(m$QDMWorstTied)"tied for the largest"else"the largest"else sprintf("rank %d of %d (1 = largest)",m$QDMWorstRank,M)
    sprintf("%s %s: corrected held-out absolute L1 bias %.3f%%; %s. Raw absolute bias %.3f%% (raw rank %d).",m$Model,m$Scenario,m$QDMAbsBiasPct,status,m$RawAbsBiasPct,m$RawWorstRank)
  },character(1))else "No models were rejected by the projection admissibility screen; all historical L1 ranks remain reported."
  writeLines(c("HISTORICAL BLOCKED L1 PERFORMANCE FOR ALL ARCHIVED GCMS",
    "Rank uses absolute percentage bias of held-out period L1. Rank 1 is the largest error; smaller error is better.",
    "This historical test is independent of the projection admissibility decision. L1 rank is not an exclusion criterion.",
    goat_window_label("The two SSP histories are not independent validation replications. Production is calibrated separately on the final observed 40 seasons."),verdict),file.path(out_dir,"Historical_heldout_L1_ranking_notes.txt"))
  draw<-function(){
    paper_panel_layout(2L,legend_height=.18,mar=c(3.3,8.8,2.8,1.1))
    panel<-0L
    for(method in c("QDM","Raw"))for(sc in c("ssp245","ssp585")){
      panel<-panel+1L;s<-a[a$Scenario==sc,];s<-s[order(s$QDMWorstRank,s$Model),]
      yy<-rev(seq_len(nrow(s)));value<-s[[paste0(method,"AbsBiasPct")]]
      lim<-c(0,max(value)*1.21);if(lim[2]<=0)lim[2]<-1
      graphics::plot(NA,xlim=lim,ylim=c(.5,nrow(s)+.5),yaxt="n",ylab="",xlab="Absolute held-out L1 bias (%)",
        main=sprintf("(%s) %s - %s",letters[panel],if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5",if(method=="QDM")"QDM corrected"else"Raw VIC"),cex.main=.95)
      graphics::axis(2,at=yy,labels=s$Model,las=1,tick=FALSE,cex.axis=.79)
      rejected_row<-s$Model%in%excluded_models
      colour<-ifelse(rejected_row,"#AD3632",if(method=="QDM")"#32678A"else"gray50")
      graphics::segments(0,yy,value,yy,col=grDevices::adjustcolor(colour,alpha.f=.55),lwd=2)
      graphics::points(value,yy,pch=ifelse(rejected_row,17,16),col=colour,cex=.9)
      graphics::text(value,yy,labels=sprintf("%.1f",value),pos=4,offset=.4,cex=.73,col=colour)
    }
    paper_legend_panel()
    graphics::legend("center",legend=c("QDM corrected","Raw VIC","Excluded by ratio screen"),
      col=c("#32678A","gray50","#AD3632"),pch=c(16,16,17),pt.cex=1.2,horiz=TRUE,bty="n",cex=1.0)
    graphics::mtext("Historical held-out L1 performance: all archived GCMs",side=3,outer=TRUE,line=.75,font=2,cex=1.15)
  }
  paper_export(draw,pdf,png,width=14.2,height=10.6)
  message(paste(verdict,collapse="\n"))
  invisible(list(ranking=a,excluded=rejected,verdict=verdict))
}




# ============================================================================
# ENSEMBLE HOMOGENEITY
# ============================================================================
# Hosking--Wallis diagnostics of genuine annual climate-model samples.
# This module does not select or exclude any model. It requires lmomRFA.

goat_hw_capture <- function(fun) {
  w <- character()
  value <- tryCatch(withCallingHandlers(fun(),warning=function(cnd) {
    w <<- c(w,conditionMessage(cnd)); invokeRestart("muffleWarning")
  }),error=function(cnd)structure(list(message=conditionMessage(cnd)),class="goat_hw_error"))
  list(value=value,warnings=unique(w))
}

goat_hw_group_seed <- function(seed, endpoint, variable) {
  # Scenarios and cohorts deliberately use the same seed. Identical samples
  # then give identical results, with no artificial Monte Carlo difference.
  x <- as.double(seed)
  for(ch in utf8ToInt(paste(endpoint,variable,sep="|")))
    x <- (x*131+ch) %% 2147483646
  as.integer(x+1)
}

goat_transferred_ensemble_homogeneity <- function(anchor_data, screen, out_dir,
    nsim=GOAT_RESAMPLES, seed=20261210L, window_fun=anchor_window,
    scenarios=c("ssp245","ssp585")) {
  if(!requireNamespace("lmomRFA",quietly=TRUE) || !requireNamespace("lmom",quietly=TRUE))
    stop("Discharge ensemble homogeneity diagnostics require the R package lmomRFA (and its lmom dependency).")
  if(length(nsim)!=1L || !is.finite(nsim) || nsim<2 || nsim!=as.integer(nsim))
    stop("Homogeneity nsim must be an integer of at least 2.")
  if(length(seed)!=1L || !is.finite(seed) || seed<1 || seed>2147483646 || seed!=as.integer(seed))
    stop("Homogeneity seed must be a positive R integer.")
  nsim <- as.integer(nsim); seed <- as.integer(seed)
  if(!is.list(anchor_data) || !is.list(anchor_data$sources) ||
     length(anchor_data$end)!=1L || !is.finite(anchor_data$end))
    stop("Malformed archive anchor object for discharge ensemble diagnostics.")
  if(!is.list(screen) || is.null(screen$retained) || is.null(screen$membership$Model))
    stop("Discharge ensemble diagnostics require the complete automatic-screen membership table.")
  archived <- as.character(screen$membership$Model)
  retained <- as.character(screen$retained)
  if(!length(archived) || anyNA(archived) || anyDuplicated(archived) ||
     anyNA(retained) || anyDuplicated(retained) || !all(retained %in% archived))
    stop("Invalid archived or retained roster for discharge ensemble diagnostics.")
  # Keep identical ordering when the two rosters coincide.
  retained <- archived[archived %in% retained]
  rosters <- list(All_candidates=archived,Retained_after_ratio_screen=retained)
  source <- Filter(function(s)isTRUE(s$Source=="GCM"),anchor_data$sources)
  if(!length(source))stop("No genuine annual GCM sources were supplied.")
  endpoints <- sort(unique(c(as.integer(anchor_data$end),
    unlist(lapply(source,function(s)as.integer(s$ends)),use.names=FALSE))))
  endpoints <- endpoints[is.finite(endpoints) & endpoints>=anchor_data$end]
  if(!length(endpoints))stop("No valid climate projection endpoints for discharge homogeneity diagnostics.")
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  anchor_years_hw <- as.integer(anchor_data$years)
  width <- goat_window_size()
  if(length(anchor_years_hw)!=width || anyNA(anchor_years_hw) || anyDuplicated(anchor_years_hw) ||
     any(diff(anchor_years_hw)<=0L) || max(anchor_years_hw)!=anchor_data$end)
    stop("Discharge homogeneity requires the exact final calibration-sized observed anchor.")
  # One common eligibility mask across both scenarios, both variables, and
  # all archived models. This prevents the retained-cohort comparison from
  # acquiring extra endpoints when a rejected model has a different ledger.
  # Do not compute H on any window that shares an observed calibration year.
  variable_ledgers <- list(Tau_scaled_discharge=c("py","future_p"),Raw_VIC_flow=c("fy","future_f"))
  eligibility <- list()
  for(endpoint in endpoints)for(scenario in scenarios)for(model in archived) {
    candidates <- Filter(function(s)isTRUE(s$Model==model)&&isTRUE(s$Scenario==scenario),source)
    for(variable in names(variable_ledgers)) {
      f <- variable_ledgers[[variable]]
      yy <- integer(); reason <- "Eligible"
      if(length(candidates)!=1L)reason <- "Missing_or_duplicate_source"
      else if(!endpoint %in% candidates[[1L]]$ends)reason <- "Missing_endpoint"
      else {
        z <- goat_hw_capture(function()window_fun(candidates[[1L]][[f[1L]]],
                                                  candidates[[1L]][[f[2L]]],endpoint))
        if(inherits(z$value,"goat_hw_error"))reason <- "Window_error"
        else if(!is.numeric(z$value)||!length(z$value)||any(!is.finite(z$value))||
                any(z$value!=as.integer(z$value))||anyDuplicated(z$value)||
                any(diff(z$value)<=0)||max(z$value)!=endpoint)reason <- "Invalid_year_ledger"
        else {
          yy <- as.integer(z$value)
          if(length(intersect(yy,anchor_years_hw)))reason <- "Overlaps_observed_anchor"
          else if(any(yy<=anchor_data$end))reason <- "Not_wholly_after_anchor"
          else if(length(yy)!=width)reason <- "Incomplete_calibration_sized_window"
        }
      }
      overlap <- intersect(yy,anchor_years_hw)
      eligibility[[length(eligibility)+1L]] <- data.frame(EndYear=endpoint,Scenario=scenario,
        Model=model,Variable=variable,AnchorYear=anchor_data$end,N=length(yy),
        WindowStart=if(length(yy))min(yy)else NA_integer_,
        WindowEnd=if(length(yy))max(yy)else NA_integer_,Years=paste(yy,collapse=" "),
        AnchorOverlapN=length(overlap),AnchorOverlapYears=paste(overlap,collapse=" "),
        SourceEligible=reason=="Eligible",Reason=reason,stringsAsFactors=FALSE)
    }
  }
  eligibility <- do.call(rbind,eligibility)
  eligible_endpoints <- endpoints[vapply(endpoints,function(y)
    all(eligibility$SourceEligible[eligibility$EndYear==y]),logical(1L))]
  eligibility$EndpointEligible <- eligibility$EndYear %in% eligible_endpoints
  utils::write.csv(eligibility,file.path(out_dir,"Homogeneity_window_eligibility.csv"),row.names=FALSE,na="")
  message("H/discordancy eligibility: ",length(eligible_endpoints),"/",length(endpoints),
    " endpoints have complete post-anchor windows in every archived model, SSP and variable.",
    if(length(eligible_endpoints))paste0(" First endpoint: ",min(eligible_endpoints),".")else" No H statistics will be reported.")
  endpoints <- eligible_endpoints

  had_rng <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  old_rng <- if(had_rng)get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)else NULL
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if(had_rng)assign(".Random.seed",old_rng,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)
  },add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  variables <- list(Tau_scaled_discharge=list(field="precip",reference="py",future="future_p",unit="m3/s"),
                    Raw_VIC_flow=list(field="flow",reference="fy",future="future_f",unit="m3/s"))
  # The screen holds the exact central production discharge targets, including
  # invalid targets for excluded candidates. Never treat raw precipitation as Q.
  targets <- screen$windows
  stopifnot(is.data.frame(targets),all(c("Model","Scenario","EndYear","PrecipYears",anchor_ratio_names,"ValidLMRatios")%in%names(targets)),
    !anyDuplicated(targets[c("Model","Scenario","EndYear")]))
  obs_q <- setNames(anchor_data$obs$Min5,anchor_data$obs$Year)
  anchor_mean <- mean(anchor_get(obs_q,anchor_years_hw))
  groups <- members <- annual <- list()
  cache <- new.env(parent=emptyenv())
  bind <- function(x,empty=data.frame())if(length(x))do.call(rbind,x)else empty
  paste_unique <- function(x)paste(unique(x[!is.na(x) & nzchar(x)]),collapse=" | ")

  for(cohort in names(rosters))for(scenario in scenarios)for(variable in names(variables)) {
    v <- variables[[variable]]; roster <- rosters[[cohort]]
    for(endpoint in endpoints) {
      group_seed <- goat_hw_group_seed(seed,endpoint,variable)
      g <- data.frame(Cohort=cohort,Scenario=scenario,Variable=variable,
        EndYear=endpoint,AnchorYear=as.integer(anchor_data$end),
        MemberCount=0L,ExpectedMembers=length(roster),MinN=NA_integer_,MaxN=NA_integer_,
        SharedYearLedger=NA,SharedYears="",SmallEnsemble=length(roster)<5L,
        Status="OK",H1Class=NA_character_,H1=NA_real_,H2=NA_real_,H3=NA_real_,
        V1=NA_real_,V2=NA_real_,V3=NA_real_,
        NullMeanV1=NA_real_,NullMeanV2=NA_real_,NullMeanV3=NA_real_,
        NullSDV1=NA_real_,NullSDV2=NA_real_,NullSDV3=NA_real_,
        RegionalLCV=NA_real_,RegionalLskewness=NA_real_,RegionalLkurtosis=NA_real_,
        NullXi=NA_real_,NullAlpha=NA_real_,NullK=NA_real_,NullH=NA_real_,
        GLOFallback=NA,NullReference="lmomRFA default reference",DiSingular=NA,
        Dcrit10=NA_real_,Dcrit05=NA_real_,
        Simulations=nsim,Seed=group_seed,Warnings="",Error="",stringsAsFactors=FALSE)
      mm <- aa <- samples <- list()
      for(model in roster) {
        candidates <- Filter(function(s)isTRUE(s$Model==model) && isTRUE(s$Scenario==scenario),source)
        m <- data.frame(Cohort=cohort,Scenario=scenario,Variable=variable,EndYear=endpoint,
          Model=model,Series="",N=0L,WindowStart=NA_integer_,WindowEnd=NA_integer_,Years="",
          Unit=v$unit,L1=NA_real_,L2=NA_real_,LCV=NA_real_,Lskewness=NA_real_,Lkurtosis=NA_real_,
          RecordStatus="OK",RecordWarnings="",RecordError="",D=NA_real_,
          Dcrit10=NA_real_,Dcrit05=NA_real_,Flag10=NA,Flag05=NA,DStatus="Not_evaluated",
          stringsAsFactors=FALSE)
        if(length(candidates)!=1L) {
          m$RecordStatus <- if(length(candidates))"Duplicate_source"else"Missing_source"
          m$RecordError <- "Expected exactly one archived source for this model and SSP."
          mm[[length(mm)+1L]] <- m; next
        }
        s <- candidates[[1L]]; m$Series <- as.character(s$Series)
        if(!endpoint %in% s$ends) {
          m$RecordStatus <- "Missing_endpoint"
          m$RecordError <- "Source does not declare this endpoint; member is not removed from the roster."
          mm[[length(mm)+1L]] <- m; next
        }
        yr <- goat_hw_capture(function()window_fun(s[[v$reference]],s[[v$future]],endpoint))
        if(inherits(yr$value,"goat_hw_error")) {
          m$RecordStatus <- "Window_error"; m$RecordError <- yr$value$message
          m$RecordWarnings <- paste_unique(yr$warnings)
          mm[[length(mm)+1L]] <- m; next
        }
        years <- yr$value
        if(!is.numeric(years) || !length(years) || any(!is.finite(years)) ||
           any(years!=as.integer(years)) || anyDuplicated(years) ||
           any(diff(years)<=0) || max(years)!=endpoint) {
          m$RecordStatus <- "Invalid_year_ledger"
          m$RecordError <- "Annual ledger must contain unique ascending integer years ending no later than its endpoint."
          mm[[length(mm)+1L]] <- m; next
        }
        years <- as.integer(years)
        # Defensive assertion: the reported H samples must match eligibility.
        stopifnot(length(years)==width,all(years>anchor_data$end),
          !length(intersect(years,anchor_years_hw)))
        m$N <- length(years); m$WindowStart <- min(years); m$WindowEnd <- max(years)
        m$Years <- paste(years,collapse=" ")
        if(variable=="Tau_scaled_discharge") {
          target <- targets[targets$Model==model & targets$Scenario==scenario & targets$EndYear==endpoint,,drop=FALSE]
          if(nrow(target)!=1L || !identical(as.character(target$PrecipYears),m$Years)) {
            m$RecordStatus <- "Missing_or_mismatched_transferred_target"
            m$RecordError <- "Expected exactly one screening target on the same precipitation year ledger."
          } else {
            tau <- as.numeric(unlist(target[1L,anchor_ratio_names],use.names=FALSE))
            m$LCV <- tau[1L];m$Lskewness <- tau[2L];m$Lkurtosis <- tau[3L]
            # Record actual production L1 (regtst normalizes away the site means).
            fyears <- window_fun(s$fy,s$future_f,endpoint)
            stopifnot(length(fyears)==width,all(fyears>anchor_data$end))
            qdm <- goat_hw_capture(function(){
              f <- matrix(anchor_get(s$flow,s$fy),nrow=1L)
              g <- matrix(anchor_get(obs_q,s$fy),nrow=1L)
              ft <- matrix(anchor_get(s$flow,fyears),nrow=1L)
              anchor_mean*focus_flow_qdm_batch(ft,g,f)/focus_flow_qdm_batch(f,g,f)
            })
            m$RecordWarnings <- paste_unique(c(yr$warnings,qdm$warnings))
            if(inherits(qdm$value,"goat_hw_error")){
              m$RecordStatus <- "QDM_L1_error";m$RecordError <- qdm$value$message
            }else{
              m$L1 <- as.numeric(qdm$value);m$L2 <- m$L1*m$LCV
              issue <- lm_ratio_issue(tau)
              if(!isTRUE(target$ValidLMRatios)||nzchar(issue)){
                m$RecordStatus <- "Inadmissible_transferred_target";m$RecordError <- issue
              }else if(!is.finite(m$L1)||m$L1<=0){
                m$RecordStatus <- "Invalid_QDM_L1";m$RecordError <- "Nonpositive or nonfinite transported mean."
              }
            }
          }
          # There is no annual synthetic Q series behind the transported ratios.
          # The actual precipitation and flow year ledgers are in the eligibility
          # and model-screen tables; the transported member statistics are below.
          mm[[length(mm)+1L]] <- m;next
        }
        values <- s[[v$field]]
        if(!is.numeric(values) || is.null(names(values)) || anyDuplicated(names(values))) {
          m$RecordStatus <- "Invalid_annual_source"
          m$RecordError <- "Annual source must be a numeric vector indexed by unique year names."
          mm[[length(mm)+1L]] <- m; next
        }
        x <- as.numeric(values[match(as.character(years),names(values))])
        aa[[length(aa)+1L]] <- data.frame(Cohort=cohort,Scenario=scenario,Variable=variable,
          EndYear=endpoint,Model=model,Series=s$Series,Year=years,Value=x,Unit=v$unit,
          stringsAsFactors=FALSE)
        if(length(x)<4L || any(!is.finite(x)) || any(x<0) || mean(x)<=0 || length(unique(x))<2L) {
          m$RecordStatus <- if(length(x)<4L)"Fewer_than_four_annual_values" else if(any(!is.finite(x)))
            "Missing_or_nonfinite_annual_value" else if(any(x<0))"Negative_annual_value" else
            if(mean(x)<=0)"Nonpositive_sample_mean"else"Constant_annual_sample"
          m$RecordError <- "Raw record cannot provide finite positive-scale sample L-moment ratios; no member was dropped."
          mm[[length(mm)+1L]] <- m; next
        }
        # Keep the raw annual vector, named by its model (RFA site).
        # regsamlmu below calculates the sample ratios for the whole cohort.
        samples[[model]] <- x
        m$RecordWarnings <- paste_unique(yr$warnings)
        mm[[length(mm)+1L]] <- m
      }
      m <- bind(mm)
      if(nrow(m)) {
        g$MemberCount <- sum(m$RecordStatus=="OK")
        positive_n <- m$N[m$N>0]
        if(length(positive_n)) {g$MinN <- min(positive_n);g$MaxN <- max(positive_n)}
        g$SharedYearLedger <- all(nzchar(m$Years)) && length(unique(m$Years))==1L
        if(isTRUE(g$SharedYearLedger))g$SharedYears <- m$Years[1L]
        g$Warnings <- paste_unique(m$RecordWarnings)
      }
      if(nrow(m)!=length(roster) || g$MemberCount!=length(roster)) {
        g$Status <- "Not_evaluated_member_input"
        g$Error <- if(nrow(m))paste(paste0(m$Model[m$RecordStatus!="OK"],": ",m$RecordStatus[m$RecordStatus!="OK"]),collapse=" | ")else"No member records"
      } else if(length(roster)<2L) {
        g$Status <- "Not_evaluated_fewer_than_two_members"
        g$Error <- "An ensemble heterogeneity measure requires at least two members."
      } else {
        # Use the original package reference calculations: as.regdata for
        # transported targets, regsamlmu for raw VIC, regtst for both.
        # Guard the actual year ledgers immediately before the package calls.
        stopifnot(all(m$N==width),all(m$WindowStart>anchor_data$end),
          all(m$WindowEnd==endpoint),
          !any(unlist(lapply(m$Years,function(z)scan(text=z,what=integer(),quiet=TRUE)),
            use.names=FALSE) %in% anchor_years_hw))
        if(variable=="Tau_scaled_discharge") {
          stopifnot(all(focus_flow_ratio_valid(as.matrix(m[anchor_ratio_names]))))
          # regtst accepts six columns; tau5 is not required for H1-H3 or D.
          regional_data <- goat_hw_capture(function()lmomRFA::as.regdata(data.frame(
            name=as.character(m$Model),n=as.integer(m$N),mean=m$L1,
            t=m$LCV,t_3=m$Lskewness,t_4=m$Lkurtosis,stringsAsFactors=FALSE)))
        }else{
          stopifnot(identical(names(samples),as.character(m$Model)),all(lengths(samples)==width))
          regional_data <- goat_hw_capture(function()lmomRFA::regsamlmu(samples,nmom=4L))
        }
        g$Warnings <- paste_unique(c(g$Warnings,regional_data$warnings))
        reg <- regional_data$value
        if(inherits(reg,"goat_hw_error")) {
          g$Status <- "Regional_data_error"; g$Error <- reg$message
          m$RecordStatus <- "Regional_data_error"; m$RecordError <- reg$message
        } else {
          stopifnot(nrow(reg)==length(roster),ncol(reg)>=6L,
            identical(as.character(reg[[1L]]),as.character(m$Model)),
            all(reg[[2L]]==width))
          m$L1 <- as.numeric(reg[[3L]])
          m$LCV <- as.numeric(reg[[4L]])
          m$L2 <- m$L1*m$LCV
          m$Lskewness <- as.numeric(reg[[5L]])
          m$Lkurtosis <- as.numeric(reg[[6L]])
          if(any(!is.finite(as.matrix(reg[,3:6])))) {
            g$Status <- "Nonfinite_sample_Lmoment_ratio"
            g$Error <- "Regional data contain nonfinite ratios; no members were dropped."
          } else {
            # Cache only identical ordered package inputs and seeds.
            key <- paste(c(group_seed,as.character(reg[[1L]]),
              sprintf("%.17g",unlist(reg[-1L],use.names=FALSE))),collapse="|")
            if(exists(key,envir=cache,inherits=FALSE))fit <- get(key,envir=cache,inherits=FALSE)
            else {
              set.seed(group_seed)
              fit <- goat_hw_capture(function()lmomRFA::regtst(reg,nsim=nsim))
              assign(key,fit,envir=cache)
            }
            g$Warnings <- paste_unique(c(g$Warnings,fit$warnings))
            r <- fit$value
            if(inherits(r,"goat_hw_error")) {
              g$Status <- "Regtst_error"; g$Error <- r$message
            } else {
              g[c("H1","H2","H3")] <- as.list(r$H)
              g[c("V1","V2","V3")] <- as.list(r$vobs)
              g[c("NullMeanV1","NullMeanV2","NullMeanV3")] <- as.list(r$vbar)
              g[c("NullSDV1","NullSDV2","NullSDV3")] <- as.list(r$vsd)
              g[c("RegionalLCV","RegionalLskewness","RegionalLkurtosis")] <- as.list(r$rmom[2:4])
              g[c("NullXi","NullAlpha","NullK","NullH")] <- as.list(r$rpara)
              # Audit the package's returned reference, without fitting it ourselves.
              g$GLOFallback <- isTRUE(unname(r$rpara[4L])==-1)
              if(isTRUE(g$GLOFallback))g$NullReference <- "lmomRFA returned kappa h=-1 (GLO)"
              if(any(!is.finite(r$H)) || any(!is.finite(r$vsd)) || any(r$vsd<=0)) {
                g$Status <- "Degenerate_null_sd"
                g$Error <- "Homogeneous simulations did not give finite H values with positive reference standard deviations."
              }
              if(is.finite(g$H1))g$H1Class <- if(g$H1<1)"Acceptably homogeneous"else if(g$H1<2)"Possibly heterogeneous"else"Definitely heterogeneous"
              rank <- qr(scale(as.matrix(reg[,4:6]),center=TRUE,scale=FALSE),tol=1e-10)$rank
              g$DiSingular <- rank<3L || any(!is.finite(r$D))
              if(length(roster)<5L) {
                m$DStatus <- "Not_interpreted_fewer_than_five_members"
              } else if(isTRUE(g$DiSingular)) {
                m$DStatus <- "Singular_ratio_covariance"
              } else {
                stopifnot(length(r$D)==nrow(m),
                  identical(as.character(r$data[[1L]]),as.character(m$Model)))
                m$D <- as.numeric(r$D)
                m$Dcrit10 <- g$Dcrit10 <- r$Dcrit[1L]
                m$Dcrit05 <- g$Dcrit05 <- r$Dcrit[2L]
                m$Flag10 <- m$D>=m$Dcrit10; m$Flag05 <- m$D>=m$Dcrit05
                m$DStatus <- "OK_reference_flags_only"
              }
            }
          }
        }
      }
      groups[[length(groups)+1L]] <- g
      if(nrow(m))members[[length(members)+1L]] <- m
      if(length(aa))annual[[length(annual)+1L]] <- bind(aa)
    }
  }
  groups <- bind(groups,data.frame(Cohort=character(),Scenario=character(),Variable=character(),
    EndYear=integer(),AnchorYear=integer(),MemberCount=integer(),Status=character(),
    H1=numeric(),H2=numeric(),H3=numeric(),GLOFallback=logical()))
  members <- bind(members,data.frame(Cohort=character(),Scenario=character(),Variable=character(),
    EndYear=integer(),Model=character(),D=numeric(),Dcrit10=numeric(),Dcrit05=numeric()))
  annual <- bind(annual,data.frame(Cohort=character(),Scenario=character(),Variable=character(),
    EndYear=integer(),Model=character(),Series=character(),Year=integer(),Value=numeric(),Unit=character()))
  stopifnot(all(annual$Year>anchor_data$end),!any(annual$Year %in% anchor_years_hw),
    all(groups$EndYear %in% eligible_endpoints),all(members$EndYear %in% eligible_endpoints),
    all(annual$EndYear %in% eligible_endpoints))
  if(nrow(groups)) stopifnot(!anyDuplicated(groups[c("Cohort","Scenario","Variable","EndYear")]))
  settings <- data.frame(Simulations=nsim,MasterSeed=seed,
    AnchorYear=anchor_data$end,AnchorYears=paste(anchor_years_hw,collapse=" "),
    WindowRule=goat_window_label("40 complete post-anchor seasons for all archived members, SSPs and both variables"),
    EligibleEndpoints=length(endpoints),FirstEligibleEndpoint=if(length(endpoints))min(endpoints)else NA_integer_,
    RNGKind="Mersenne-Twister / Inversion / Rejection",SeedKey="Endpoint and variable only",
    lmomRFA=as.character(utils::packageVersion("lmomRFA")),lmom=as.character(utils::packageVersion("lmom")),
    ArchivedMembers=length(archived),RetainedMembers=length(retained),
    ArchivedRoster=paste(archived,collapse="; "),RetainedRoster=paste(retained,collapse="; "),
    stringsAsFactors=FALSE)
  for(pair in list(list(groups,"Homogeneity_windows.csv"),list(members,"Homogeneity_members.csv"),
      list(annual,"Homogeneity_annual_samples.csv"),list(settings,"Homogeneity_settings.csv")))
    utils::write.csv(pair[[1L]],file.path(out_dir,pair[[2L]]),row.names=FALSE,na="")
  writeLines(c("HOSKING-WALLIS REFERENCE DIAGNOSTICS OF TRANSPORTED DISCHARGE RATIOS AND RAW VIC",
    "Each model is treated as a site; each SSP and rolling endpoint is analyzed separately. These are index-distribution shape diagnostics, not tests that model means agree.",
    "The primary variable uses each model's anchored tau-scaled discharge ratios from Model_screen_windows.csv and QDM-derived L1. The raw VIC benchmark uses raw September five-day minima (m3/s), before QDM or shape transfer.",
    "For transferred targets construct lmomRFA::as.regdata(name, n, mean, t, t_3, t_4) directly (six columns; no tau5 or invented annual Q samples). n is the calibration-sized target-window length. For raw VIC use regsamlmu(samples, nmom=4). Both go to regtst(regional_data, nsim=nsim). H, D and reference parameters are package outputs. All record-length weights are equal; transferred targets and exact ledgers are exported, annual values only for raw VIC.",
    "H and discordancy are reported only for complete calibration-sized windows whose actual year ledgers are wholly after, and share no years with, the final observed anchor. All archived members, both SSPs and both variables must pass this window eligibility rule. The same eligible endpoints are used for both cohorts; omitted endpoints and reasons are in Homogeneity_window_eligibility.csv. No H is computed for the anchor or partly overlapping windows.",
    "Transported targets share the observed anchor, so common-anchor equality is imposed, not evidence of homogeneity. H and D are reference diagnostics of their dispersion, not calibrated hypothesis tests of independent sample L-moments. All production projections retain original coverage.",
    "All archived models and the separately screened production roster are analyzed as two fixed cohorts. Missing, invalid or inadmissible targets (or invalid raw VIC records) prevent evaluation of that entire group and never silently remove a member. The all-candidate curve is absent where any candidate target fails admissibility.",
    "The existing production population-ratio gate is applied to transported targets only. No population L-moment lower-bound gate is imposed on finite-sample raw VIC estimates.",
    "The package's unmodified regtst routine handles the homogeneous reference distribution and simulations internally. Returned reference parameters and warnings are retained for transparency; no separate kappa/GLO fit, simulation, or reference-moment calculation is performed. See https://search.r-project.org/CRAN/refmans/lmomRFA/html/regtst.html.",
    "H_j=(V_j-mean(V_j under the simulated homogeneous reference))/sd(V_j under that reference). V1 is the weighted SD of L-CV; V2 the weighted mean Euclidean distance in L-CV/L-skewness; V3 the weighted mean distance in L-skewness/L-kurtosis.",
    "Conventional H1 guidance is <1 acceptably homogeneous, 1 to <2 possibly heterogeneous, >=2 definitely heterogeneous under the reference assumptions. H2 and H3 are complementary diagnostics. These categories are not p-values or a guarantee of homogeneity.",
    "Shared observed anchor and estimated transfer factors, climate-model genealogy/dependence, shared forcing, serial dependence and changing distributions within each calibration-sized window can violate the independent identically distributed reference. H values are conditional reference diagnostics, not calibrated significance tests for a dependent climate ensemble. No Gaussian p-values are calculated.",
    "Overlapping rolling windows are not independent tests. The retained cohort is conditional on a full-projection-horizon target-admissibility screen; before/after H comparisons are descriptive, not independent validation of that screen.",
    "Discordancy Di is a within-ensemble Mahalanobis diagnostic of the input ratio vectors, separate from distance to theoretical family curves. Both numerical critical values returned by regtst are exported as reference flags only; the figure labels the first returned numerical cutoff for each cohort. Fewer than five members or singular three-ratio covariance suppress Di interpretation and flags.",
    "Neither H nor Di, null-fit fallbacks, significance labels or missing records change production membership, weights, family selection, means, uncertainty calculations or outputs.",
    "Monte Carlo seeds depend only on endpoint and variable; identical regional inputs produce identical SSP results. The caller's RNG kind and seed are restored exactly.",
    paste("Simulations per evaluated window:",nsim),
    paste("lmomRFA version:",as.character(utils::packageVersion("lmomRFA"))),
    paste("lmom version:",as.character(utils::packageVersion("lmom")))),file.path(out_dir,"Homogeneity_methods.txt"))
  message("Discharge ensemble homogeneity: ",sum(groups$Status=="OK"),"/",nrow(groups),
    " groups evaluated with lmomRFA. No membership changes.")
  list(groups=groups,members=members,annual=annual,settings=settings,eligibility=eligibility,out_dir=out_dir)
}

# Scientific displays for the discharge Hosking-Wallis reference diagnostics.
# These figures do not change model selection, production weights or fits.
goat_homogeneity_settings <- function(nsim=NULL) {
  if(is.null(nsim))nsim<-Sys.getenv("GOAT_HOMOGENEITY_SIMS",unset=as.character(GOAT_RESAMPLES))
  list(nsim=goat_production_resamples(nsim,"GOAT_HOMOGENEITY_SIMS"))
}

goat_homogeneity_plot_h <- function(result,path) {
  d<-result$groups
  need<-c("Cohort","Scenario","Variable","EndYear","MemberCount","H1","H2","H3","GLOFallback")
  if(!is.data.frame(d)||!all(need%in%names(d)))stop("Incomplete discharge homogeneity table for plotting.")
  if(!nrow(d)) {
    paper_pdf(path,width=13.8,height=11.6,pointsize=11)
    on.exit(grDevices::dev.off(),add=TRUE)
    for(v in c("Tau-scaled five-day September discharge","Raw VIC five-day September minima (benchmark)")) {
      graphics::plot.new(); graphics::title(main=paste("Ensemble heterogeneity:",v))
      graphics::text(.5,.5,"No complete calibration-sized windows wholly after the observed anchor.")
    }
    return(invisible(path))
  }
  variables<-c("Tau_scaled_discharge","Raw_VIC_flow")
  titles<-c(Tau_scaled_discharge="Tau-scaled five-day September discharge",Raw_VIC_flow="Raw VIC five-day September minima (benchmark)")
  scenarios<-c("ssp245","ssp585");cohorts<-c("All_candidates","Retained_after_ratio_screen")
  cols<-c(All_candidates="#777777",Retained_after_ratio_screen="#245E83")
  line_types<-c(All_candidates=2L,Retained_after_ratio_screen=1L)
  descriptions<-c("H1: L-CV dispersion","H2: L-CV / L-skewness dispersion","H3: L-skewness / L-kurtosis dispersion")
  stopifnot(all(d$EndYear %in% result$eligibility$EndYear[result$eligibility$EndpointEligible]))
  xr<-range(d$EndYear[is.finite(d$EndYear)])+c(-.5,.5)
  ticks<-sort(unique(c(min(d$EndYear),pretty(xr,n=6L),max(d$EndYear))))
  ticks<-ticks[ticks>=min(d$EndYear)&ticks<=max(d$EndYear)]
  paper_pdf(path,width=13.8,height=11.6,pointsize=11)
  on.exit(grDevices::dev.off(),add=TRUE)
  for(variable in variables) {
    paper_panel_layout(3L,legend_height=.26,mar=c(2.5,4.4,2.1,.8))
    graphics::par(mgp=c(2.65,.65,0))
    v<-d[d$Variable==variable,,drop=FALSE]
    for(j in 1:3)for(sc in scenarios) {
      metric<-paste0("H",j)
      yr<-range(c(0,1,2,v[[metric]][is.finite(v[[metric]])]))
      pad<-max(diff(yr)*.05,.08);yr<-yr+c(-pad,pad)
      graphics::plot(NA,xlim=xr,ylim=yr,xlab="",ylab=descriptions[j],
        main=paste0("(",letters[(j-1L)*2L+match(sc,scenarios)],") ",if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5"),cex.main=.95,xaxs="i",xaxt="n")
      graphics::axis(1,at=ticks)
      graphics::abline(h=1,lty=3,lwd=.8,col="#555555")
      graphics::abline(h=2,lty=4,lwd=.8,col="#555555")
      for(cohort in cohorts) {
        z<-v[v$Scenario==sc&v$Cohort==cohort,,drop=FALSE]
        z<-z[order(z$EndYear),,drop=FALSE]
        if(!nrow(z))next
        graphics::lines(z$EndYear,z[[metric]],col=cols[cohort],lty=line_types[cohort],lwd=1.35)
        if(sum(is.finite(z[[metric]]))==1L)graphics::points(z$EndYear,z[[metric]],col=cols[cohort],pch=16,cex=.6)
      }
    }
    paper_legend_panel()
    graphics::legend(.5,.50,legend=c("All candidate models","After ratio-admissibility screen","H = 1","H = 2"),
      col=c(cols,"#555555","#555555"),lty=c(line_types,3,4),lwd=c(1.6,1.6,.8,.8),
      xjust=.5,yjust=.5,ncol=4L,bty="n",cex=1.0)
    # Reference interpretation is provided in Homogeneity_methods.txt and the caption.
    graphics::mtext(paste0("Ensemble heterogeneity: ",titles[variable]),3,outer=TRUE,line=.75,font=2,cex=1.15)
  }
  invisible(path)
}

goat_homogeneity_plot_h1_clean <- function(result,path) {
  d<-result$groups
  need<-c("Cohort","Scenario","Variable","EndYear","MemberCount","H1")
  if(!is.data.frame(d)||!all(need%in%names(d)))stop("Incomplete discharge homogeneity table for plotting.")
  d<-d[d$Variable%in%c("Tau_scaled_discharge","Raw_VIC_flow"),,drop=FALSE]
  if(any(d$Cohort=="Retained_after_ratio_screen")) {
    d<-d[d$Cohort=="Retained_after_ratio_screen",,drop=FALSE]
  } else {
    d<-d[d$Cohort=="All_candidates",,drop=FALSE]
  }
  if(!nrow(d)) {
    paper_pdf(path,width=11.2,height=5.8,pointsize=11)
    on.exit(grDevices::dev.off(),add=TRUE)
    graphics::plot.new(); graphics::title(main="Ensemble heterogeneity (H1)")
    graphics::text(.5,.5,"No complete calibration-sized windows wholly after the observed anchor.")
    return(invisible(path))
  }
  titles<-c(ssp245="SSP2-4.5",ssp585="SSP5-8.5")
  line_cols<-c(Tau_scaled_discharge="#A75B4E",Raw_VIC_flow="#245E83")
  line_types<-c(Tau_scaled_discharge=1L,Raw_VIC_flow=2L)
  line_lwd<-c(Tau_scaled_discharge=1.8,Raw_VIC_flow=1.6)
  labels<-c(Tau_scaled_discharge="Tau-scaled discharge",Raw_VIC_flow="Raw VIC")
  xr<-range(d$EndYear[is.finite(d$EndYear)])+c(-.5,.5)
  ticks<-sort(unique(c(min(d$EndYear),pretty(xr,n=6L),max(d$EndYear))))
  ticks<-ticks[ticks>=min(d$EndYear)&ticks<=max(d$EndYear)]
  yr<-range(c(0,1,2,d$H1[is.finite(d$H1)]))
  pad<-max(diff(yr)*.06,.08); yr<-yr+c(-pad,pad)
  paper_pdf(path,width=11.2,height=5.8,pointsize=11)
  on.exit(grDevices::dev.off(),add=TRUE)
  paper_panel_layout(2L,legend_height=.24,mar=c(3.1,4.2,2.0,.8))
  graphics::par(mgp=c(2.45,.7,0))
  for(sc in c("ssp245","ssp585")) {
    graphics::plot(NA,xlim=xr,ylim=yr,xlab="Window end year",ylab="H1",
      main=titles[sc],cex.main=.98,xaxs="i",xaxt="n")
    graphics::axis(1,at=ticks)
    graphics::abline(h=1,lty=3,lwd=.8,col="#666666")
    graphics::abline(h=2,lty=4,lwd=.8,col="#666666")
    z<-d[d$Scenario==sc,,drop=FALSE]
    for(v in c("Tau_scaled_discharge","Raw_VIC_flow")) {
      q<-z[z$Variable==v,,drop=FALSE]
      q<-q[order(q$EndYear),,drop=FALSE]
      if(!nrow(q))next
      graphics::lines(q$EndYear,q$H1,col=line_cols[v],lty=line_types[v],lwd=line_lwd[v])
      if(sum(is.finite(q$H1))==1L)graphics::points(q$EndYear,q$H1,col=line_cols[v],pch=16,cex=.7)
    }
  }
  paper_legend_panel()
  graphics::legend(.5,.52,
    legend=c(labels["Tau_scaled_discharge"],labels["Raw_VIC_flow"],"H1 = 1","H1 = 2"),
    col=c(line_cols["Tau_scaled_discharge"],line_cols["Raw_VIC_flow"],"#666666","#666666"),
    lty=c(line_types["Tau_scaled_discharge"],line_types["Raw_VIC_flow"],3,4),
    lwd=c(line_lwd["Tau_scaled_discharge"],line_lwd["Raw_VIC_flow"],.8,.8),
    xjust=.5,yjust=.5,ncol=4L,bty="n",cex=1.0)
  graphics::mtext("Post-anchor ensemble heterogeneity (H1)",3,outer=TRUE,line=.75,font=2,cex=1.12)
  invisible(path)
}

goat_homogeneity_plot_discordancy <- function(result,path) {
  d<-result$members
  need<-c("Cohort","Scenario","Variable","EndYear","Model","D","Dcrit10","Dcrit05")
  if(!is.data.frame(d)||!all(need%in%names(d)))stop("Incomplete member discordancy table for plotting.")
  if(!nrow(d)) {
    paper_pdf(path,width=14.4,height=10.6,pointsize=11)
    on.exit(grDevices::dev.off(),add=TRUE)
    for(v in c("Tau-scaled five-day September discharge","Raw VIC five-day September minima (benchmark)")) {
      graphics::plot.new(); graphics::title(main=paste("Member discordancy:",v))
      graphics::text(.5,.5,"No complete calibration-sized windows wholly after the observed anchor.")
    }
    return(invisible(path))
  }
  variables<-c("Tau_scaled_discharge","Raw_VIC_flow")
  titles<-c(Tau_scaled_discharge="Tau-scaled five-day September discharge",Raw_VIC_flow="Raw VIC five-day September minima (benchmark)")
  cohorts<-c("All_candidates","Retained_after_ratio_screen");scenarios<-c("ssp245","ssp585")
  cohort_titles<-c(All_candidates="All candidate models",Retained_after_ratio_screen="After ratio-admissibility screen")
  colours<-c(Below="#D7E3E9",Above="#A75B4E",Undefined="#E5E5E5")
  stopifnot(all(d$EndYear %in% result$eligibility$EndYear[result$eligibility$EndpointEligible]))
  xr<-range(d$EndYear[is.finite(d$EndYear)])+c(-.5,.5)
  ticks<-sort(unique(c(min(d$EndYear),pretty(xr,n=6L),max(d$EndYear))))
  ticks<-ticks[ticks>=min(d$EndYear)&ticks<=max(d$EndYear)]
  paper_pdf(path,width=14.4,height=10.6,pointsize=11)
  on.exit(grDevices::dev.off(),add=TRUE)
  for(variable in variables) {
    paper_panel_layout(2L,legend_height=.18,mar=c(2.6,8.1,4.2,.7))
    graphics::par(mgp=c(2,.55,0))
    for(cohort in cohorts)for(sc in scenarios) {
      z<-d[d$Variable==variable&d$Cohort==cohort&d$Scenario==sc,,drop=FALSE]
      models<-sort(unique(as.character(z$Model)))
      crit<-unique(z$Dcrit10[is.finite(z$Dcrit10)])
      stopifnot(length(crit)<=1L)
      cutoff_label<-if(length(crit))sprintf("D cutoff = %.3f",crit)else"D cutoff undefined"
      graphics::plot(NA,xlim=xr,ylim=c(.5,max(1L,length(models))+.5),axes=FALSE,xlab="",ylab="",
        main=paste0("(",letters[(match(cohort,cohorts)-1L)*2L+match(sc,scenarios)],") ",
          if(sc=="ssp245")"SSP2-4.5"else"SSP5-8.5","\n",cohort_titles[cohort],"\n",cutoff_label),cex.main=.88,xaxs="i")
      graphics::axis(1,at=ticks,cex.axis=.8)
      if(length(models))graphics::axis(2,at=rev(seq_along(models)),labels=models,las=1,tick=FALSE,cex.axis=.78)
      graphics::box(bty="l")
      if(!length(models)) {
        graphics::text(mean(xr),1,"No members available",cex=.85)
        next
      }
      category<-rep("Undefined",nrow(z))
      defined<-is.finite(z$D)&is.finite(z$Dcrit10)
      category[defined]<-"Below"
      category[which(defined&z$D>=z$Dcrit10)]<-"Above"
      row<-length(models)-match(z$Model,models)+1L
      graphics::rect(z$EndYear-.49,row-.36,z$EndYear+.49,row+.36,col=colours[category],border=NA)
    }
    paper_legend_panel()
    graphics::legend("center",legend=c("Below D cutoff","At/above D cutoff","Undefined"),
      fill=colours,border=NA,horiz=TRUE,bty="n",cex=1.0)
    graphics::mtext(paste0("Member discordancy: ",titles[variable]),3,outer=TRUE,line=.75,font=2,cex=1.15)
  }
  invisible(path)
}

# --- Observed-only goodness-of-fit benchmark (integrated from original GoF.R) ---
# Same observations, theoretical nodes, distribution fits and exact covariance functions
# as the manuscript's observed moment analysis. This benchmark is descriptive,
# not a new projection model, a family-selection gate, or independent validation.
# ============================================================================
# Observed goodness-of-fit and threshold frequencies
# ============================================================================
goat_gof <- new.env(parent=environment())
evalq({
fit_family <- goat$fit_family
ms_family_nodes <- goat$ms_family_nodes
ms_unrestricted_profile <- goat$ms_unrestricted_profile
ms_shape_stats <- goat$ms_shape_stats
PD <- c("GEV", "GNO", "GPA", "GLO", "PE3")
PD_COLORS <- c(GEV="#C36953", GNO="#9874AF", GPA="#B89A40",
               GLO="#4F8CAB", PE3="#6E966C")
GOF <- c("KS", "ChiSquare", "CvM", "AD", "ADL", "Low_D6", "LogLik")
GOF_LABEL <- c(KS="KS", ChiSquare="Chi-square", CvM="CvM", AD="AD", ADL="Lower-tail AD",
               Low_D6="Lower-tail D6", LogLik="Log-likelihood")
GOF_COL <- stats::setNames(c("#517F9C", "#B89A40", "#9874AF", "#6E966C", "#C36953", "#4F8CAB", "#666666"),GOF)
CDF_EPS <- 1e-5 # Das (2026), Section 2.2. Only CvM/AD/ADL use the clipping.
SHORTFALL <- 2.7 # Optional consequence diagnostic; NOT an eighth GOF criterion.

# The same unrestricted theoretical family nodes as the manuscript.
make_surfaces <- function(o) ms_family_nodes(step=o$curve_step)[PD]
profile_surfaces <- function(mu,S,surfaces) ms_unrestricted_profile(mu,S,surfaces)

# Distribution endpoints are used ONLY to evaluate CDF/PDF correctly.
# They do not exclude any family or alter the Mahalanobis distances.
fit_bounds <- function(p,family) {
  a <- as.numeric(p$para); loc <- a[1]; scale <- a[2]; k <- a[3]
  lo <- -Inf; hi <- Inf
  if(family=="GPA") lo <- loc
  if(family=="PE3" && k>0) lo <- loc-2*scale/k
  if(family %in% c("GEV","GNO","GLO") && k<0) lo <- loc+scale/k
  if(family %in% c("GEV","GNO","GLO","GPA") && k>0) hi <- loc+scale/k
  if(family=="PE3" && k<0) hi <- loc-2*scale/k
  c(lo,hi)
}

# Compute the fitted CDF at observations; explicitly handle points outside the
# model support. Do not silently clip out-of-support points for KS or chi-square.
fit_cdf <- function(x,p,bounds) {
  u <- suppressWarnings(tryCatch(as.numeric(lmomco::par2cdf(x,p)),error=function(e) rep(NA_real_,length(x))))
  if(length(u)!=length(x)) u <- rep(NA_real_,length(x))
  u[x<=bounds[1]] <- 0
  u[x>=bounds[2]] <- 1
  if(any(!is.finite(u)) || any(u < -1e-10 | u > 1+1e-10)) return(rep(NA_real_,length(x)))
  pmin(1,pmax(0,u))
}

# EDF criteria: Das (2026), eqs. 1 and 3; ADL is the reflected form of
# his upper-tail eq. 2, equivalent to Luceno (2006), Table 2, ADL.
# KS is the standard two-sided supremum (Vivekanandan 2025, section 2.2).
# Pearson chi-square uses floor(n/5) equal-probability bins (7 at n=36),
# chosen in advance; every bin has expected count n/k, at least 5.
edf_scores <- function(u) {
  n <- length(u); i <- seq_len(n)
  if(!n || any(!is.finite(u)) || any(u<0 | u>1) || any(diff(u)< -1e-12))
    return(stats::setNames(rep(NA_real_,5),GOF[1:5]))
  u <- sort(u)
  ks <- max(i/n-u,u-(i-1)/n)
  k <- as.integer(floor(n/5))
  bins <- findInterval(u,seq(0,1,length.out=k+1L),rightmost.closed=TRUE,all.inside=TRUE)
  counts <- tabulate(bins,nbins=k); expected <- n/k
  stopifnot(sum(counts)==n,expected>=5-1e-12)
  chi <- sum((counts-expected)^2/expected)
  v <- pmax(CDF_EPS,pmin(1-CDF_EPS,u)); w <- (2*i-1)/n
  cvm <- sum((v-(2*i-1)/(2*n))^2)+1/(12*n)
  ad <- -n-sum(w*(log(v)+log1p(-rev(v))))
  adl <- -1.5*n+2*sum(v)-sum(w*log(v))
  c(KS=ks,ChiSquare=chi,CvM=cvm,AD=max(0,ad),ADL=max(0,adl))
}

# Vivekanandan (2025), eq. 5, adapted from six largest to six smallest
# observations; observed order statistics and Weibull positions i/(n+1).
low_d6_stat <- function(x,p) {
  n <- length(x); m <- min(n,6L)
  q <- suppressWarnings(tryCatch(as.numeric(lmomco::par2qua(seq_len(m)/(n+1),p)),error=function(e) numeric()))
  if(length(q)!=m || any(!is.finite(q)) || mean(x)<=0) return(NA_real_)
  sum(abs(sort(x)[seq_len(m)]-q))/mean(x)
}

# Das (2026), eq. 4: log likelihood at the LM fit, NOT maximum likelihood
# estimation, AIC, or BIC. A zero density is a genuine worst likelihood (-Inf),
# not a missing score. A singular infinite density or failed computation is NA.
loglik_stat <- function(x,p,bounds) {
  if(any(x<bounds[1] | x>bounds[2])) return(list(value=-Inf,status="Outside fitted support"))
  v <- suppressWarnings(tryCatch(as.numeric(lmomco::par2pdf(x,p)),error=function(e) numeric()))
  if(length(v)!=length(x) || anyNA(v) || any(v<0)) return(list(value=NA_real_,status="Density calculation failed"))
  if(any(is.infinite(v))) return(list(value=NA_real_,status="Singular endpoint density"))
  if(any(v==0)) return(list(value=-Inf,status="Zero density"))
  list(value=sum(log(v)),status="Finite")
}

# No GOF p-values: parameters estimated on the same observations; the goal is
# comparative ranking, not accept/reject tests. Export the CDF clipping and
# support diagnostics so numerical issues cannot masquerade as good fits.
score_fit <- function(x,p,family) {
  if(is.null(p)) return(c(as.list(stats::setNames(rep(NA_real_,length(GOF)),GOF)),
    list(OutsideSupport=NA_integer_,CDFClipped=NA_integer_,LogLikStatus="Fit failed",F_2p7=NA_real_)))
  x <- sort(x); bounds <- fit_bounds(p,family); u <- fit_cdf(x,p,bounds)
  ll <- loglik_stat(x,p,bounds)
  metrics <- c(edf_scores(u),Low_D6=low_d6_stat(x,p),LogLik=ll$value)
  c(as.list(metrics),list(OutsideSupport=sum(x<bounds[1] | x>bounds[2]),
    CDFClipped=if(anyNA(u)) NA_integer_ else sum(u<CDF_EPS | u>1-CDF_EPS),
    LogLikStatus=ll$status,F_2p7=fit_cdf(SHORTFALL,p,bounds)))
}

# Compare scores without subtracting two infinities. A score of -Inf for
# LogLik remains evaluable against any finite likelihood. Return -1 when B is
# preferred, +1 when A is preferred, 0 for ties, NA for numerical failures.
loss_score <- function(x,metric) if(metric=="LogLik") -x else x
valid_score <- function(x,metric) !is.na(x) & (is.finite(x) | (metric=="LogLik" & x==-Inf))
compare_score <- function(a,b,metric,tol) {
  if(!valid_score(a,metric) || !valid_score(b,metric)) return(NA_integer_)
  a <- loss_score(a,metric); b <- loss_score(b,metric)
  if(a==b || (is.finite(a) && is.finite(b) && abs(b-a)<=tol)) return(0L)
  if(b>a) 1L else -1L
}

# Family selection uses only unrestricted Mahalanobis distance; GOF scores
# the conventional L-moment fit for every family without additional filters.
compute_window <- function(a,idx,o,surfaces) {
  d <- a[idx,,drop=FALSE]
  stopifnot(nrow(d)==o$window,all(diff(d$Year)>0))
  x <- as.numeric(d$SepMin5_m3s)
  stat <- ms_shape_stats(x)
  issue <- lm_ratio_issue(stat$tau)
  # Population ratio bounds are checked and reported for the observed sample.
  # Sampling error can put a valid sample estimate outside those bounds; do
  # not censor measured data or restrict the theoretical family grid.
  if(nzchar(issue)) warning("Observed GOF window ",min(d$Year),"-",max(d$Year),": ",issue,
                         "; retaining the empirical estimate for comparison.",call.=FALSE)
  prof <- profile_surfaces(unname(stat$tau),stat$S,surfaces)
  dd <- vapply(prof,`[[`,numeric(1),"D")
  critical <- stats::qchisq(c(.5,.95),df=3)
  selected <- PD[which.min(dd)]
  touch50 <- dd^2<=critical[1L]+1e-10
  touch95 <- dd^2<=critical[2L]+1e-10
  status <- if(any(touch50)) "Intersects nominal 50% joint region" else "Nearest; outside nominal 50% joint region"
  L <- stats::setNames(stat$L,paste0("L",1:4))
  pp <- stats::setNames(lapply(PD,function(f) fit_family(L,f)),PD)
  diagnostics <- do.call(rbind,lapply(PD,function(f)as.data.frame(score_fit(x,pp[[f]],f),stringsAsFactors=FALSE)))
  fitted_params <- t(vapply(pp,function(p) if(is.null(p)) rep(NA_real_,3L) else as.numeric(p$para),numeric(3L)))
  bounds <- t(vapply(PD,function(f)if(is.null(pp[[f]])) c(NA_real_,NA_real_) else fit_bounds(pp[[f]],f),numeric(2L)))
  fit_ok <- vapply(pp,function(p)!is.null(p),logical(1))
  nearest <- t(vapply(prof,`[[`,numeric(3L),"point"))
  fam <- data.frame(FirstYear=min(d$Year),LastYear=max(d$Year),n=nrow(d),
    Years=paste(d$Year,collapse=" "),Family=PD,FitMethod="Conventional L-moments",
    D=unname(dd),D2=unname(dd^2),
    Intersects50=unname(touch50),Intersects95=unname(touch95),
    FitValid=unname(fit_ok),Selected=PD==selected,ValidLMRatios=!nzchar(issue),LMRatioIssue=issue,
    diagnostics,EmpiricalF_2p7=mean(x<SHORTFALL),
    tau2=unname(stat$tau[1L]),tau3=unname(stat$tau[2L]),tau4=unname(stat$tau[3L]),L1=unname(L[1L]),
    NearestTau2=nearest[,1L],NearestTau3=nearest[,2L],NearestTau4=nearest[,3L],
    Location=fitted_params[,1L],Scale=fitted_params[,2L],Shape=fitted_params[,3L],
    LowerSupport=bounds[,1L],UpperSupport=bounds[,2L],SelectionStatus=status,row.names=NULL)
  list(families=fam,cov=stat$S,annual=d,selected=selected)
}

# Every unordered family pair in each window; each metric retains its own
# denominator, ties, invalid fits, and the correct orientation for likelihood.
comparison_pairs <- function(fam,o) {
  all_pairs <- utils::combn(PD,2L,simplify=FALSE)
  windows <- sort(unique(fam$FirstYear))
  out <- vector("list",length(windows)*length(all_pairs)*length(GOF)); k <- 0L
  for(w in windows) {
    z <- fam[fam$FirstYear==w,,drop=FALSE]
    for(p in all_pairs) {
      a <- z[z$Family==p[1L],,drop=FALSE]; b <- z[z$Family==p[2L],,drop=FALSE]
      for(metric in GOF) {
        k <- k+1L; delta_d <- b$D-a$D
        direction <- compare_score(a[[metric]],b[[metric]],metric,o$tie_tol)
        comparable <- is.finite(delta_d) && !is.na(direction)
        d_tied <- comparable && abs(delta_d)<=o$tie_tol
        g_tied <- comparable && direction==0L
        agree <- if(!comparable || d_tied || g_tied) NA else sign(delta_d)==direction
        out[[k]] <- data.frame(FirstYear=w,LastYear=a$LastYear,n=a$n,FamilyA=p[1L],FamilyB=p[2L],
          Metric=metric,D_A=a$D,D_B=b$D,GOF_A=a[[metric]],GOF_B=b[[metric]],
          DeltaD_B_minus_A=delta_d,AbsoluteDistanceGap=abs(delta_d),
          DeltaGOF_B_minus_A=b[[metric]]-a[[metric]],
          DeltaLoss_B_minus_A=loss_score(b[[metric]],metric)-loss_score(a[[metric]],metric),
          Comparable=comparable,DistanceTie=d_tied,GOFTie=g_tied,Agree=agree)
      }
    }
  }
  do.call(rbind,out)
}

summarize_concordance <- function(pairs) {
  do.call(rbind,lapply(GOF,function(metric) {
    z <- pairs[pairs$Metric==metric,,drop=FALSE]; usable <- !is.na(z$Agree)
    wins <- sum(z$Agree[usable]); losses <- sum(!z$Agree[usable])
    data.frame(Metric=metric,TotalPairs=nrow(z),Evaluated=sum(usable),Agreement=wins,Disagreement=losses,
      Ties=sum(z$Comparable & (z$DistanceTie | z$GOFTie)),Invalid=sum(!z$Comparable),
      AgreementPct=if(any(usable)) 100*wins/sum(usable) else NA_real_)
  }))
}

summarize_by_gap <- function(pairs) {
  bins <- c("<0.3","0.3-0.7",">=0.7")
  pairs$GapBin <- cut(pairs$AbsoluteDistanceGap,breaks=c(-Inf,.3,.7,Inf),labels=bins,right=FALSE)
  do.call(rbind,lapply(GOF,function(metric) do.call(rbind,lapply(bins,function(g) {
    z <- pairs[pairs$Metric==metric & !is.na(pairs$GapBin) & pairs$GapBin==g,,drop=FALSE]; ok <- !is.na(z$Agree)
    data.frame(Metric=metric,DistanceGap=g,Total=nrow(z),Evaluated=sum(ok),Agreed=sum(z$Agree[ok]),
      AgreementPct=if(any(ok)) 100*mean(z$Agree[ok]) else NA_real_)
  }))))
}

# All eight criteria have equal status. Rank each family on each window.
# Average ranks for ties, including tied -Inf log likelihoods (worst).
# Complete five-family windows only; missing fits are not promoted to good ranks.
CRITERIA <- c("D", GOF)
CRITERION_LABEL <- c(D="Mahalanobis",GOF_LABEL)
CRITERION_SHORT <- c(D="Mahal.",KS="KS",ChiSquare="Chi-sq.",CvM="CvM",AD="AD",
                     ADL="ADL",Low_D6="D6",LogLik="LogLik")

rank_comparison <- function(fam,o) {
  rows <- list(); pair_rows <- list()
  family_pairs <- utils::combn(PD,2L,simplify=FALSE)
  for(yr in sort(unique(fam$FirstYear))) {
    z <- fam[fam$FirstYear==yr,,drop=FALSE]
    stopifnot(nrow(z)==length(PD),setequal(z$Family,PD),!anyDuplicated(z$Family))
    z <- z[match(PD,z$Family),,drop=FALSE]
    for(m in CRITERIA) {
      sc <- z[[m]]; complete <- all(valid_score(sc,m))
      ranks <- rep(NA_real_,length(PD))
      if(complete) {
        for(i in seq_along(PD)) {
          direction <- vapply(seq_along(PD),function(j)compare_score(sc[i],sc[j],m,o$tie_tol),integer(1))
          ranks[i] <- 1+sum(direction==-1L)+.5*(sum(direction==0L)-1L)
        }
        stopifnot(abs(sum(ranks)-sum(seq_along(PD)))<1e-8)
      }
      rows[[length(rows)+1L]] <- data.frame(FirstYear=yr,LastYear=z$LastYear[1],
        Family=PD,Criterion=m,Score=sc,Rank=ranks,Complete=complete,stringsAsFactors=FALSE)
    }
    for(p in family_pairs) {
      a <- z[match(p[1],z$Family),]; b <- z[match(p[2],z$Family),]
      signs <- vapply(CRITERIA,function(m)compare_score(a[[m]],b[[m]],m,o$tie_tol),integer(1))
      pair_rows[[length(pair_rows)+1L]] <- data.frame(FirstYear=yr,LastYear=z$LastYear[1],
        FamilyA=p[1],FamilyB=p[2],as.list(signs),check.names=FALSE)
    }
  }
  ranks <- do.call(rbind,rows); rownames(ranks)<-NULL
  directions <- do.call(rbind,pair_rows); rownames(directions)<-NULL
  # Use the same set of complete windows for all aggregate mean ranks.
  complete_years <- sort(unique(ranks$FirstYear))
  complete_years <- complete_years[vapply(complete_years,function(y)all(ranks$Complete[ranks$FirstYear==y]),logical(1))]
  use <- ranks[ranks$FirstYear %in% complete_years,,drop=FALSE]
  M <- matrix(NA_real_,length(CRITERIA),length(PD),dimnames=list(CRITERIA,PD))
  mean_rows <- list()
  for(m in CRITERIA) {
    for(f in PD) {
      v <- use$Rank[use$Criterion==m & use$Family==f]
      if(length(v)) M[m,f] <- mean(v)
      mean_rows[[length(mean_rows)+1L]] <- data.frame(Criterion=m,Family=f,MeanRank=M[m,f],
          CompleteWindows=length(v))
    }
  }
  mean_rank <- do.call(rbind,mean_rows)
  mean_rank$OverallRank <- ave(mean_rank$MeanRank,mean_rank$Criterion,FUN=function(v)rank(v,ties.method="average",na.last="keep"))
  # Symmetric rank concordance: each family pair is compared under two criteria.
  # Exclude ties in either criterion and missing values, just as in the original comparison.
  A <- N <- matrix(NA_real_,length(CRITERIA),length(CRITERIA),dimnames=list(CRITERIA,CRITERIA))
  summary <- list()
  for(m in CRITERIA) for(k in CRITERIA) {
    a <- directions[[m]]; b <- directions[[k]]
    comparable <- !is.na(a)&!is.na(b)
    evaluated <- comparable & a!=0L & b!=0L
    total <- sum(evaluated); agreed <- sum(a[evaluated]==b[evaluated]);
    N[m,k] <- total; A[m,k] <- if(total>0)100*agreed/total else NA_real_
    summary[[length(summary)+1L]] <- data.frame(CriterionA=m,CriterionB=k,
      TotalPairs=length(a),Evaluated=total,Agreement=agreed,Disagreement=total-agreed,
      Ties=sum(comparable & (a==0L | b==0L)),Invalid=sum(!comparable),AgreementPct=A[m,k])
  }
  stopifnot(isTRUE(all.equal(A,t(A))),isTRUE(all.equal(N,t(N))))
  list(ranks=ranks,mean_rank=mean_rank,mean_matrix=M,agreement=A,evaluated=N,
       agreement_summary=do.call(rbind,summary),directions=directions,
       complete_years=complete_years)
}

# Monochrome publication-style table panels. Each cell gives the underlying
# statistic rather than an inferred accuracy or percentage loss.
make_figures <- function(rank_result,gap_sum,out,rank_pdf,distance_gap_pdf) {
  pdf <- rank_pdf
  paper_pdf(pdf,width=13.0,height=6.7,pointsize=12)
  tryCatch({
    graphics::layout(matrix(c(1,2),1L,2L),widths=c(1,1.32))
    graphics::par(mar=c(1.8,8.3,4.5,1.0),family=paper_font(),las=1,mgp=c(1.5,.35,0),tcl=0,xaxs="i",yaxs="i")
    draw_matrix <- function(M,row_labels,col_labels,title,rank=FALSE) {
      nr <- nrow(M); nc <- ncol(M)
      graphics::plot.new(); graphics::plot.window(xlim=c(.5,nc+.5),ylim=c(nr+.5,.5),xaxs="i",yaxs="i")
      for(i in seq_len(nr)) for(j in seq_len(nc)) {
        v <- M[i,j]
        # Darker cells: smaller mean ranks, or higher agreement.
        shade <- if(!is.finite(v)) 1 else if(rank) .25+.73*(v-1)/4 else .98-.67*pmax(0,pmin(1,(v-50)/50))
        shade <- max(.20,min(1,shade))
        graphics::rect(j-.5,i-.5,j+.5,i+.5,col=grDevices::gray(shade),border="gray72",lwd=.55)
        label <- if(!is.finite(v)) "NA" else if(rank) sprintf("%.2f",v) else sprintf("%.1f",v)
        winner <- rank && is.finite(v) && v<=min(M[i,],na.rm=TRUE)+1e-10
        graphics::text(j,i,label,cex=.91,col=if(shade<.56)"white"else"black",font=if(winner)2L else 1L)
      }
      graphics::axis(2,at=seq_len(nr),labels=row_labels,las=1,tick=FALSE,cex.axis=.90,line=0)
      graphics::axis(3,at=seq_len(nc),labels=col_labels,las=1,tick=FALSE,cex.axis=.88,line=0)
      graphics::mtext(title,3,line=2.3,cex=1.10,font=2)
      graphics::box(lwd=.65)
    }
    draw_matrix(rank_result$mean_matrix,unname(CRITERION_LABEL[CRITERIA]),PD,
                "(a) Mean family rank",rank=TRUE)
    graphics::mtext(sprintf("%d common windows; 1 = highest ranked",length(rank_result$complete_years)),1,line=.75,cex=.79)
    draw_matrix(rank_result$agreement,unname(CRITERION_LABEL[CRITERIA]),unname(CRITERION_SHORT[CRITERIA]),
                "(b) Pairwise rank agreement (%)")
    graphics::mtext("Ties and invalid pairs excluded",1,line=.75,cex=.79)
  },finally=grDevices::dev.off())

  # Draw the requested distance-gap manuscript figure; no accuracy claim.
  gap_pdf <- distance_gap_pdf
  paper_pdf(gap_pdf,width=7.4,height=5.2,pointsize=12)
  tryCatch({
    graphics::par(mar=c(4.0,4.2,2.5,1.0),family=paper_font(),las=1,mgp=c(2.1,.7,0),tcl=-.25)
    bins <- c("<0.3","0.3-0.7",">=0.7")
    graphics::plot(1:3,rep(NA_real_,3),ylim=c(0,100),xlim=c(.9,3.1),xaxt="n",
      xlab="Absolute Mahalanobis distance gap",ylab="Agreement (%)",main="Ranking agreement by distance gap",bty="l")
    graphics::axis(1,at=1:3,labels=bins);graphics::abline(h=50,lty=3,col="gray70")
    for(i in seq_along(GOF)) {
      z <- gap_sum[gap_sum$Metric==GOF[i],]; z <- z[match(bins,z$DistanceGap),]
      graphics::lines(1:3,z$AgreementPct,type="b",col="black",pch=i,lty=(i-1L)%%5L+1L,lwd=1.1)
    }
    graphics::legend("bottomright",legend=unname(GOF_LABEL[GOF]),col="black",pch=seq_along(GOF),
      lty=(seq_along(GOF)-1L)%%5L+1L,ncol=2,bty="n",cex=.75)
  },finally=grDevices::dev.off())
  invisible(pdf)
}

write_comparison <- function(fam,o,out,rank_pdf,distance_gap_pdf) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  pairs <- comparison_pairs(fam,o); pair_sum <- summarize_concordance(pairs)
  gap_sum <- summarize_by_gap(pairs); ranks <- rank_comparison(fam,o)
  # The new symmetric comparison must reproduce the original Mahalanobis row.
  stopifnot(isTRUE(all.equal(unname(ranks$agreement["D",GOF]),pair_sum$AgreementPct,tolerance=1e-10)),
            all(ranks$evaluated["D",GOF]==pair_sum$Evaluated))
  utils::write.csv(fam,file.path(out,"Rolling_calibration_window_Family_Metrics.csv"),row.names=FALSE)
  utils::write.csv(pairs,file.path(out,"Pairwise_Mahalanobis_GOF.csv"),row.names=FALSE)
  utils::write.csv(pair_sum,file.path(out,"Pairwise_Concordance_Summary.csv"),row.names=FALSE)
  utils::write.csv(gap_sum,file.path(out,"Concordance_by_Distance_Gap.csv"),row.names=FALSE)
  utils::write.csv(ranks$ranks,file.path(out,"Window_Family_Ranks_All_Criteria.csv"),row.names=FALSE)
  utils::write.csv(ranks$mean_rank,file.path(out,"Mean_Family_Ranks_All_Criteria.csv"),row.names=FALSE)
  utils::write.csv(ranks$mean_matrix,file.path(out,"Mean_Rank_Matrix.csv"))
  utils::write.csv(ranks$agreement,file.path(out,"Criterion_Rank_Agreement_Matrix.csv"))
  utils::write.csv(ranks$evaluated,file.path(out,"Criterion_Rank_Agreement_Denominators.csv"))
  utils::write.csv(ranks$agreement_summary,file.path(out,"Criterion_Rank_Agreement_Summary.csv"),row.names=FALSE)
  utils::write.csv(ranks$directions,file.path(out,"Window_Family_Pair_Preferences.csv"),row.names=FALSE)
  utils::write.csv(data.frame(FirstYear=ranks$complete_years),file.path(out,"Mean_Rank_Common_Windows.csv"),row.names=FALSE)
  report <- make_figures(ranks,gap_sum,out,rank_pdf,distance_gap_pdf)
  message("Mean family ranks (",length(ranks$complete_years)," common complete windows):")
  print(round(ranks$mean_matrix,2))
  message("Pairwise rank agreement (%):")
  print(round(ranks$agreement,1))
  invisible(report)
}

}, envir=goat_gof)

# A single approved observational extraction for both new figures. Never read
# proxy values or resampled/projected values as observed annual minima.
anchor_review_annual <- function(root) {
  a <- anchor_september(root,"08NH004")
  stopifnot(nrow(a)>=goat_window_size(),all(diff(a$Year)>0L),all(is.finite(a$Min5)),all(a$Min5>=0))
  data.frame(Year=a$Year,SepMin5_m3s=a$Min5)
}

anchor_review_gof <- function(annual,out,rank_pdf,distance_gap_pdf) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  a <- annual
  o <- list(window=goat_window_size(),curve_step=.001,tie_tol=1e-10)
  surfaces <- goat_gof$make_surfaces(o)
  starts <- seq_len(nrow(a)-o$window+1L)
  results <- lapply(starts,function(i)goat_gof$compute_window(a,seq.int(i,i+(goat_window_size()-1L)),o,surfaces))
  fam <- do.call(rbind,lapply(results,`[[`,"families"))
  stopifnot(nrow(fam)==length(starts)*length(goat_gof$PD),
    all(fam$n==goat_window_size()),all(table(fam$LastYear)==length(goat_gof$PD)))
  utils::write.csv(a,file.path(out,"Annual_September_5Day_Minima.csv"),row.names=FALSE)
  cov_rows <- do.call(rbind,lapply(results,function(r){
    V<-r$cov; z<-r$annual
    data.frame(FirstYear=min(z$Year),LastYear=max(z$Year),n=nrow(z),
      Years=paste(z$Year,collapse=" "),Cov_tau2_tau2=V[1,1],Cov_tau2_tau3=V[1,2],
      Cov_tau2_tau4=V[1,3],Cov_tau3_tau3=V[2,2],Cov_tau3_tau4=V[2,3],Cov_tau4_tau4=V[3,3])
  }))
  utils::write.csv(cov_rows,file.path(out,"Window_Covariance_3D.csv"),row.names=FALSE)
  goat_gof$write_comparison(fam,o,out,rank_pdf,distance_gap_pdf)
  writeLines(c(
    "Observed Goat River: Mahalanobis distance versus seven conventional GOF criteria.",
    sprintf(goat_window_label("%d overlapping windows of 40 complete approved observed September seasons. No filling calendar gaps."),length(starts)),
    "Mahalanobis: Wang and Hutson (2013), section 3.1, exact empirical-bootstrap covariance of L-moments plus ratio delta method, extended to three ratios. Unrestricted minimum over theoretical family nodes, with free L-CV profiled out; equivalent marginal 2D distance. Nominal region intersection is descriptive, not an acceptance gate.",
    sprintf("The same five L1/L2/L3 fits are scored on the same observed samples with KS, Pearson chi-square (%d equiprobable bins; expected count %.6g per bin), CvM, AD, lower-tail AD, lower-tail D6 and log likelihood. PIT clipping 1e-5 only for CvM/AD/ADL. No fitted-sample p-values.",floor(o$window/5),o$window/floor(o$window/5)),
    "Low_D6 retains the original GoF.R definition: six smallest observed flows versus quantiles at i/(n+1), normalized by observed mean. The separate threshold return-period figure uses Gringorten; the GOF benchmark is intentionally unchanged.",
    "Log likelihood at L-moment fits is maximized; -Inf for zero density is worst, not missing. All eight ranking criteria have equal status. Mean ranks use windows complete for all criteria. Pairwise agreement excludes ties (absolute tolerance 1e-10) and invalid comparisons separately; denominators exported.",
    "This is a same-sample comparison of alternative criteria. Close rankings do not identify the true family. Overlapping windows and family pairs are dependent; do not treat agreement as independent validation or a formal significance test. This diagnostic does not select production models or modify production covariance/family selection.",
    "Vivekanandan (2025), Natural Hazards 121:19097-19116. https://doi.org/10.1007/s11069-025-07558-9",
    "Das (2026), Stochastic Environmental Research and Risk Assessment 40:270. https://doi.org/10.1007/s00477-026-03402-z",
    "Luceno (2006), Computational Statistics & Data Analysis 51:904-917. https://doi.org/10.1016/j.csda.2005.09.011",
    "Shin et al. (2012), Stochastic Environmental Research and Risk Assessment. https://doi.org/10.1007/s00477-011-0463-y"),
    file.path(out,"README_methods.txt"))
  invisible(list(families=fam,rankings=rank_pdf,distance_gap=distance_gap_pdf))
}

# Gringorten plotting positions (1963); Hewa et al. (2007), section 3.2,
# equation (2), applied to minima. The observed event proportion is kept
# separately. A plotting position is not an empirical event fraction.
anchor_gringorten_positions <- function(q) {
  stopifnot(length(q)>0L,all(is.finite(q)),all(q>=0))
  q<-sort(as.numeric(q)); n<-length(q)
  p<-(rank(q,ties.method="average")-.44)/(n+.12)
  data.frame(Discharge=q,Rank=rank(q,ties.method="average"),N=n,
    GringortenProbability=p,GringortenReturnPeriod=1/p)
}
anchor_threshold_frequency <- function(q,threshold) {
  stopifnot(length(threshold)==1L,is.finite(threshold),length(q)>0L)
  a<-anchor_gringorten_positions(q); n<-nrow(a); k<-sum(q<threshold)
  limits<-as.numeric(stats::binom.test(k,n,conf.level=.95)$conf.int)
  # Midranks for ties; interpolate within the observed range only.
  # A threshold below the sample minimum is not assigned a pseudo-event.
  pp<-NA_real_
  if(threshold>=min(a$Discharge) && threshold<=max(a$Discharge)) {
    b<-a[!duplicated(a$Discharge),,drop=FALSE]
    if(nrow(b)==1L) {if(threshold==b$Discharge[1L])pp<-b$GringortenProbability[1L]} else
      pp<-stats::approx(b$Discharge,b$GringortenProbability,xout=threshold,method="linear",rule=1,ties="ordered")$y
  }
  data.frame(N=n,Threshold_m3s=threshold,Shortfalls=k,Empirical_probability=k/n,
    Empirical_probability_lower95=limits[1L],Empirical_probability_upper95=limits[2L],
    Empirical_return_period_years=if(k>0L)n/k else NA_real_,
    Empirical_status=if(k>0L)"Finite"else"No observed shortfalls",
    Gringorten_probability=pp,Gringorten_return_period_years=if(is.finite(pp)&&pp>0)1/pp else NA_real_,
    Gringorten_status=if(is.finite(pp))"Within observed range"else if(threshold<min(a$Discharge))"Below sample minimum"else"Above sample maximum")
}

anchor_review_thresholds <- function(annual,scores,out,pdf) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  a<-annual; thresholds<-c(2.7,3.7); n<-nrow(a)
  win<-scores[scores$Source=="Observed" & scores$Case=="Observed" & scores$Metric%in%c("P_lt_2.7","P_lt_3.7"),,drop=FALSE]
  stopifnot(nrow(win)==2L*(n-(goat_window_size()-1L)),!anyDuplicated(win[c("EndYear","Metric")]),
    setequal(win$EndYear,a$Year[goat_window_size():n]),all(win$FlowN==goat_window_size()))
  rows<-list(); pos<-list()
  add<-function(sample,idx,fitted=NULL){
    z<-a[idx,,drop=FALSE]; yr<-z$Year; q<-z$SepMin5_m3s
    p<-anchor_gringorten_positions(q)
    pos[[length(pos)+1L]]<<-cbind(Sample=sample,StartYear=min(yr),EndYear=max(yr),p)
    for(th in thresholds){
      r<-anchor_threshold_frequency(q,th)
      f<-if(is.null(fitted))NULL else fitted[fitted$Metric==paste0("P_lt_",th),,drop=FALSE]
      if(!is.null(fitted))stopifnot(nrow(f)==1L,identical(as.integer(strsplit(trimws(f$FlowYears),"[[:space:]]+")[[1L]]),as.integer(yr)))
      prob<-if(is.null(f))NA_real_ else f$Estimate
      rows[[length(rows)+1L]]<<-cbind(Sample=sample,StartYear=min(yr),EndYear=max(yr),Years=anchor_years(yr),r,
        Shortfall_years=anchor_years(yr[q<th]),Fitted_family=if(is.null(f))NA_character_ else as.character(f$Family),
        Fitted_probability=prob,Fitted_return_period_years=if(is.finite(prob)&&prob>0)1/prob else if(is.finite(prob)&&prob==0)Inf else NA_real_,
        Fitted_probability_lower95=if(is.null(f))NA_real_ else f$Lower95,
        Fitted_probability_upper95=if(is.null(f))NA_real_ else f$Upper95,
        Fitted_band_available=if(is.null(f))NA_integer_ else f$BandAvailable)
    }
  }
  add("Full record",seq_len(n))
  for(i in seq_len(n-(goat_window_size()-1L))){
    idx<-seq.int(i,i+(goat_window_size()-1L)); end<-a$Year[tail(idx,1L)]
    add(goat_window_label("Rolling 40 seasons"),idx,win[win$EndYear==end,,drop=FALSE])
  }
  d<-do.call(rbind,rows); rownames(d)<-NULL
  utils::write.csv(d,file.path(out,"Observed_threshold_return_periods.csv"),row.names=FALSE,na="")
  utils::write.csv(do.call(rbind,pos),file.path(out,"Observed_Gringorten_plotting_positions.csv"),row.names=FALSE,na="")
  utils::write.csv(a,file.path(out,"Annual_September_5Day_Minima.csv"),row.names=FALSE)
  writeLines(c("Threshold comparison for the observed Goat River record (WSC 08NH004).",
    goat_window_label("Complete approved September seasons only; annual minimum consecutive five-day mean wholly within September. Rolling sample has 40 observed seasons; calendar gaps are not filled. Year ledgers are checked against the exact observed production fits."),
    "Observed counts: k=sum(Q<q); p_emp=k/n; T_emp=n/k. Zero events: no finite count-based return period is estimable.",
    "Empirical probability limits are two-sided 95% Clopper-Pearson exact binomial intervals from stats::binom.test(k,n,conf.level=.95), assuming independent annual events with constant probability within the sample. Empirical_probability and its lower95/upper95 limits are stored as probabilities from 0 to 1; multiply by 100 for percentages.",
    "Gringorten (1963): F_i=(i-0.44)/(n+0.12), i=ascending rank (midranks for tied observations); T_i=1/F_i. Linear interpolation in discharge within the observed range, never extrapolation. T_G(q)=1/F_G(q). A plotting position is not an event proportion.",
    "Fitted probability/return period: F(q; estimated family parameters), T_fit=1/F(q). Observed point-selected production fits are reused without refitting. A fitted F=0 gives infinite return period; not drawn as a finite value. No full-record parametric fit is added; the full record is an empirical reference.",
    "Gringorten, I.I. (1963). A plotting rule for extreme probability paper. Journal of Geophysical Research 68(3), 813-814. https://doi.org/10.1029/JZ068i003p00813",
    "Hewa, G.A.; Wang, Q.J.; McMahon, T.A.; Nathan, R.J.; Peel, M.C. (2007). Generalized extreme value distribution fitted by LH moments for low-flow frequency analysis. Water Resources Research 43, W06301. Section 3.2, equation (2). https://doi.org/10.1029/2006WR004913"),
    file.path(out,"README_methods.txt"))
  goat_threshold_summary(d,out)
  anchor_plot_threshold_review(d,pdf)
  invisible(d)
}

anchor_plot_threshold_review <- function(d,pdf) {
  paper_pdf(pdf,width=13,height=5.7,pointsize=12)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::layout(matrix(c(1L,2L,3L,3L),ncol=2L,byrow=TRUE),heights=c(4.4,1.0))
  graphics::par(oma=c(.1,.1,.2,.1),family=paper_font(),mgp=c(2.2,.65,0),tcl=-.25)
  draw<-function(x,y,col,lty=1,pch=NA_integer_,lwd=1.5){
    at<-which(is.finite(y)&y>0)
    if(!length(at))return(invisible(NULL))
    for(ii in split(at,cumsum(c(TRUE,diff(at)!=1L|diff(x[at])!=1L)))){
      graphics::lines(x[ii],y[ii],col=col,lty=lty,lwd=lwd)
      if(!is.na(pch)||length(ii)==1L)graphics::points(x[ii],y[ii],col=col,pch=if(is.na(pch))16L else pch,cex=.63)
    }
  }
  for(j in seq_along(c(2.7,3.7))){
    th<-c(2.7,3.7)[j]; z<-d[d$Sample==goat_window_label("Rolling 40 seasons")&d$Threshold_m3s==th,,drop=FALSE]; z<-z[order(z$EndYear),]
    all<-d[d$Sample=="Full record"&d$Threshold_m3s==th,,drop=FALSE]
    x<-z$EndYear; v<-c(z$Empirical_return_period_years,z$Gringorten_return_period_years,z$Fitted_return_period_years,all$Empirical_return_period_years,all$Gringorten_return_period_years)
    v<-v[is.finite(v)&v>0]; logaxis<-max(v)/min(v)>4
    lim<-range(v); if(diff(lim)==0)lim<-lim*c(.9,1.1)
    zero_y<-if(logaxis)max(v)*1.22 else max(v)+.13*diff(lim)
    ylim<-if(logaxis)c(lim[1]*.88,zero_y*1.13) else c(max(0,lim[1]-.08*diff(lim)),if(any(z$Shortfalls==0L))zero_y+.10*diff(lim) else lim[2]+.10*diff(lim))
    graphics::par(mar=c(3.3,4.4,2.4,1.1))
    graphics::plot(NA,NA,xlim=range(x)+c(-.8,.8),ylim=ylim,log=if(logaxis)"y"else"",axes=FALSE,xlab="Window end year",ylab="Return period (years)",xaxs="i",yaxs="i")
    ticks<-if(logaxis)pretty(log10(v),n=5) else pretty(lim,n=5)
    if(logaxis){ticks<-sort(unique(c(10^ticks,10^floor(log10(min(v)))*c(2,3,4,5,6,8))))}
    ticks<-ticks[ticks>=ylim[1]&ticks<=ylim[2]]
    graphics::abline(h=ticks,col="#E8E8E8",lwd=.7)
    graphics::axis(1,at=sort(unique(c(min(x),seq(ceiling(min(x)/10)*10,floor(max(x)/10)*10,by=10),max(x)))));graphics::axis(2,at=ticks,labels=format(ticks,digits=3,trim=TRUE,scientific=FALSE),las=1);graphics::box(bty="l")
    graphics::title(main=paste0("(",letters[j],")  Q < ",th," m3/s"),adj=0,font.main=2,cex.main=1.0)
    if(is.finite(all$Empirical_return_period_years))graphics::abline(h=all$Empirical_return_period_years,col="gray48",lty=2,lwd=1.2)
    if(is.finite(all$Gringorten_return_period_years))graphics::abline(h=all$Gringorten_return_period_years,col="#A46731",lty=3,lwd=1.2)
    draw(x,z$Fitted_return_period_years,"#32678A",lwd=2)
    draw(x,z$Empirical_return_period_years,"#222222",pch=16L)
    draw(x,z$Gringorten_return_period_years,"#A46731",lty=1,pch=1L)
    if(any(z$Shortfalls==0L)){
      graphics::points(x[z$Shortfalls==0L],rep(zero_y,sum(z$Shortfalls==0L)),pch=4,col="#222222",cex=.8)
      # Crosses are identified in the legend; interpretation belongs in the text.
    }
    # Full-record counts are in the summary CSV, not in the panel footer.
  }
  paper_legend_panel()
  graphics::legend(.5,.50,legend=c("Observed count-based","Gringorten-interpolated","Fitted rolling window","Count-based full record","Gringorten full record","No observed shortfalls"),
    col=c("#222222","#A46731","#32678A","gray48","#A46731","#222222"),lty=c(1,1,1,2,3,NA),pch=c(16,1,NA,NA,NA,4),
    lwd=c(1.5,1.5,2,1.2,1.2,1),bty="n",ncol=3L,xjust=.5,yjust=.5,cex=.84)
  # Explanatory notes and citations belong in README_methods.txt and the text.
  invisible(pdf)
}

# Optional fast regeneration from the saved production results, without rerunning
# climate/hydrology/bootstrap calculations or modifying an archived PDF book.
anchor_replot_observed_review <- function(results_dir){
  results_dir<-normalizePath(results_dir,mustWork=TRUE)
  goat_tau_restore(results_dir)
  root<-focus_input_root()
  a<-anchor_review_annual(root)
  src<-file.path(results_dir,"Tables","Projection","Rolling_anchored_estimates.csv")
  if(!file.exists(src))stop("Saved observed fit table missing: ",src)
  scores<-utils::read.csv(src,stringsAsFactors=FALSE,check.names=FALSE)
  out<-file.path(results_dir,"Figures","Replotted_Observed_Review")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  g<-file.path(out,"02b_GoF_Distribution_Rankings.pdf")
  t<-file.path(out,"09b_Observed_threshold_return_periods.pdf")
  anchor_review_gof(a,file.path(out,"GOF_tables"),g,file.path(out,"02c_GoF_Distance_gap.pdf"))
  anchor_review_thresholds(a,scores,file.path(out,"Threshold_tables"),t)
  message("Replotted observed evidence without refitting projections: ",out)
  invisible(c(g,t))
}

# The saved scores include exact metric values, ranks, split sizes, coefficient
# intervals, covariance and admissibility counts. RDS draw banks stay in Results.
# ============================================================================
# Publication, automatic ZIP export and main workflow
# ============================================================================
goat_predictor_export_files <- function() c(goat_predictor_file("scores"),
  "Stationary_reference_scores.csv","Consecutive_climate_predictors.csv","Observation_split_years.csv",
  "Common_annual_predictor_inputs.csv","Selected_predictor.csv",
  "Selected_predictor_common_record_scores.csv","Discovery_screen_methods.txt")

# Export the manuscript figures plus predictor tables after publication.
# Use the existing macOS zip utility; no extra R packages are required.
goat_zip_manuscript_figures <- function(results_dir) {
  tryCatch({
    figures <- normalizePath(file.path(results_dir,"Figures","Manuscript_Figures"),mustWork=TRUE)
    downloads <- path.expand("~/Downloads")
    dir.create(downloads,recursive=TRUE,showWarnings=FALSE)
    downloads <- normalizePath(downloads,mustWork=TRUE)
    files <- list.files(figures,recursive=TRUE,all.files=FALSE,include.dirs=FALSE)
    if(!length(files) || !any(grepl("[.]pdf$",files,ignore.case=TRUE)))
      stop("No manuscript figure PDFs to archive.")
    stopifnot("03_Historical_ellipsoid_traces.pdf" %in% files,
      !any(basename(files)%in%c("14a_Automatic_Lmoment_ratio_screen.pdf",
      "14a_Automatic_Lmoment_ratio_screen.png")))
    predictor_dir <- file.path(results_dir,"Tables","Historical_validation","Climate_predictor_screen")
    predictor_files <- goat_predictor_export_files()
    if(!all(file.exists(file.path(predictor_dir,predictor_files))))
      stop("Missing predictor tables: ",paste(predictor_files[!file.exists(file.path(predictor_dir,predictor_files))],collapse=", "))
    export_root <- tempfile(".Goat_River_export_",tmpdir=downloads)
    dir.create(export_root)
    on.exit(unlink(export_root,recursive=TRUE),add=TRUE)
    if(!file.copy(figures,export_root,recursive=TRUE))stop("Cannot stage manuscript figures.")
    bundle <- file.path(export_root,basename(figures))
    tab <- file.path(bundle,"Climate_predictor_screen")
    dir.create(tab)
    if(!all(file.copy(file.path(predictor_dir,predictor_files),tab)))stop("Cannot stage predictor tables.")
    files <- c(files,file.path("Climate_predictor_screen",predictor_files))
    rfa_dir <- file.path(results_dir,"Tables","Historical_validation","Ellipsoids")
    rfa_files <- file.path(rfa_dir,c("Historical_RFA_ensemble_scores.csv","Historical_RFA_H1.csv",
      "Historical_RFA_H1_members.csv","Historical_RFA_H1_methods.txt"))
    for(rfa_file in rfa_files[file.exists(rfa_files)]) {
      if(!file.copy(rfa_file,bundle))stop("Cannot stage historical ensemble diagnostic: ",rfa_file)
      files <- c(files,basename(rfa_file))
    }
    zip_program <- Sys.which("zip")
    if(!nzchar(zip_program)) stop("The zip command is not installed.")
    destination <- file.path(downloads,"Goat_River_Manuscript_Figures.zip")
    staged <- tempfile(".Goat_River_Manuscript_Figures_",tmpdir=downloads,fileext=".zip")
    previous_wd <- getwd()
    on.exit({setwd(previous_wd);unlink(staged)},add=TRUE,after=FALSE)
    setwd(bundle)
    status <- utils::zip(staged,files=files,flags="-q9X",zip=zip_program)
    if(!isTRUE(status==0L) || !file.exists(staged)) stop("ZIP creation failed.")
    archived <- utils::unzip(staged,list=TRUE)$Name
    if(!identical(sort(archived),sort(files))) stop("ZIP contents do not match the staged manuscript figures and predictor tables.")
    # Replace the prior download only when the new archive has been verified.
    if(!file.rename(staged,destination)) stop("Cannot publish the completed ZIP: ",destination)
    message("Manuscript figure and predictor-table ZIP: ",destination)
    invisible(destination)
  },error=function(e){
    warning("Manuscript figures were saved successfully, but the Downloads ZIP could not be created: ",
      conditionMessage(e),call.=FALSE)
    invisible(NULL)
  })
}

run_goat_focused_manuscript <- function(input_dir=NULL, output_dir=NULL,
    flow_bootstraps=NULL, flow_seed=NULL, flow_cores=NULL, homogeneity_sims=NULL) {
  message("Goat River analysis | ",GOAT_ANALYSIS_VERSION)
  goat_reset_model_selection()
  flow_settings <- focus_flow_settings(flow_bootstraps,flow_seed,flow_cores)
  homogeneity_settings <- goat_homogeneity_settings(homogeneity_sims)
  options(goat.downloader_mode=FALSE)
  deps <- c("lmomco","lmomRFA","sf","qpdf","curl","jsonlite","ncdf4","png")
  missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing))stop("Install required R packages with: install.packages(c(",
    paste(sprintf("\"%s\"",missing),collapse=", "),"))")
  root <- focus_input_root(input_dir)
  managed_results <- is.null(output_dir)
  results_root <- if (managed_results) results_init(file.path(goat$ms_rscript_folder(),"Results")) else NULL
  if (managed_results) output_dir <- focus_timestamped_results(results_root)
  if (length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir))
    stop("Output must be a single nonempty folder path.")
  output_dir <- path.expand(output_dir)
  dir.create(dirname(output_dir),recursive=TRUE,showWarnings=FALSE)
  parent <- normalizePath(dirname(output_dir),mustWork=TRUE)
  output_dir <- file.path(parent,basename(output_dir))
  if (file.exists(output_dir)) stop("Refusing to overwrite existing results: ", output_dir)
  stage <- tempfile(".Results_staging_",tmpdir=parent)
  if(!dir.create(stage))stop("Cannot create results directory.")
  on.exit(focus_preserve_interrupted_run(stage,output_dir,results_root),add=TRUE)
  tables_root <- file.path(stage,"Tables");dir.create(tables_root)
  # Keep historical calibration diagnostics separate from production outputs.
  data_dir <- file.path(tables_root,"Historical_validation");dir.create(data_dir)
  projection_dir <- file.path(tables_root,"Projection")
  exclusion_dir <- file.path(tables_root,"Model_exclusion")
  homogeneity_dir <- file.path(tables_root,"Ensemble_homogeneity")
  plates <- file.path(stage,"Figures");dir.create(plates)
  manuscript_plates <- file.path(plates,"Manuscript_Figures")
  diagnostic_plates <- file.path(plates,"Diagnostic_Figures")
  dir.create(manuscript_plates);dir.create(diagnostic_plates)
  figure <- function(filename)file.path(manuscript_plates,filename)
  diagnostic <- function(filename)file.path(diagnostic_plates,filename)
  message("Evaluating all climate predictors on identical complete water years before calibration.")
  screen <- focus_predictor_screen_data(root,file.path(data_dir,"Climate_predictor_screen"),flow_settings)
  goat_tau_initialize(root,flow_settings)
  focus_screen_assert_full_record(screen,goat_tau_state$annual,file.path(data_dir,"Climate_predictor_screen"))
  message("Fitting historical comparison regions for all archived GCMs; automatic model screening occurs before production projections.")
  inputs <- focus_prepare(root,data_dir,exclusion_dir)
  message("Preparing satellite maps and true interannual monthly discharge ranges.")
  map_pdf <- figure("01_Watershed_and_hydrograph.pdf")
  focus_map(root,data_dir,map_pdf,table_dir=file.path(data_dir,"Map"))
  rolling <- utils::read.csv(file.path(data_dir,"Observed","Observed_calibration_window_rolling_ratios.csv"))
  obs_pdf <- figure("02_Observed_rolling_ratio_points.pdf")
  theory <- utils::read.csv(file.path(data_dir,"Ellipsoids","Population_3D_family_surfaces.csv"))
  curves <- unique(theory[c("Family","Lskew","Lkurt")])
  write_rolling_comparison(focus_goat_rolling_long(rolling), curves, "goat", sub("\\.pdf$","",obs_pdf))
  review_annual <- anchor_review_annual(root)
  gof_pdf <- diagnostic("02b_GoF_Distribution_Rankings.pdf")
  gof_gap_pdf <- figure("02c_GoF_Distance_gap.pdf")
  message("Comparing Mahalanobis ranking against the seven conventional goodness-of-fit criteria on observed windows.")
  anchor_review_gof(review_annual,file.path(data_dir,"Mahalanobis_GOF"),gof_pdf,gof_gap_pdf)
  focus_station_weather_rolling(data_dir)
  message("Comparing measured Goat with the stationary reference and bootstrap-selected regularized precipitation transfer.")
  paired_transfer <- focus_observed_transfer(data_dir,root)
  paired_test <- screen$paired
  paired_test$theory <- paired_transfer$theory
  screen_file <- figure("02d_Climate_screen_and_precipitation_transfer.pdf")
  optimized_file <- figure("02e_Optimized_precipitation_transfer.pdf")
  focus_screen_and_transfer_figure(screen,paired_test,screen_file,
    out_png=figure("02d_Climate_screen_and_precipitation_transfer.png"))
  focus_screen_and_transfer_figure(NULL,paired_transfer,optimized_file,
    out_png=figure("02e_Optimized_precipitation_transfer.png"),optimized=TRUE)
  gcm_points <- focus_gcm_point_data(data_dir)
  utils::write.csv(gcm_points,file.path(data_dir,"GCM_AugSep_precipitation_ratio_points.csv"),row.names=FALSE,na="")
  shells_pdf <- figure("03_Historical_ellipsoid_traces.pdf")
  message("Drawing paired later-period raw VIC and regularized transfer comparisons.")
  focus_ellipsoids(data_dir,shells_pdf,homogeneity_sims=homogeneity_settings$nsim,
    homogeneity_seed=flow_settings$seed)
  precip_pdf <- diagnostic("06_Creston_precipitation.pdf")
  focus_trace_tables(data_dir,precip_pdf,input_root=root)
  message("Evaluating raw and QDM-corrected L1 against held-out Goat River observations.")
  l1_pdf <- figure("04a_QDM_L1_evaluation.pdf")
  focus_l1_evaluation_tables(data_dir,file.path(data_dir,"L1_evaluation"),B=flow_settings$B,
    members_all=inputs$archive_annual,exclusion_dir=exclusion_dir)
  focus_arrow_baseline(data_dir,file.path(data_dir,"L1_evaluation"))
  anchor_validation_l1_plot(data_dir,l1_pdf)
  message("Plotting the complete precipitation time traces in L-moment ratio space.")
  precip_trace <- utils::read.csv(file.path(data_dir,"Creston_precipitation_calibration_window_traces.csv"),
                                  stringsAsFactors=FALSE)
  trace_lmrd_pdf <- diagnostic("06a_Creston_precipitation_LMRD.pdf")
  trace_lmrd_png <- diagnostic("06a_Creston_precipitation_LMRD.png")
  focus_trace_lmrd_plot(precip_trace, theory, trace_lmrd_pdf, trace_lmrd_png)
  trace_lmrd_html <- diagnostic("06a_Creston_precipitation_LMRD.html")
  focus_trace_lmrd_viewer(precip_trace, theory, trace_lmrd_html)
  if (!all(file.exists(c(trace_lmrd_png,trace_lmrd_html)))) stop("Missing standalone precipitation LMRD export.")
  message(goat_window_label("Comparing the early Creston baseline, PNWNAmet and CMIP6 against the last 40 shared Creston seasons."))
  holdout <- focus_precip_holdout40(data_dir, file.path(data_dir, "Creston_calibration_window"))
  holdout_pdf <- diagnostic("06b_Creston_calibration_window_historical_comparison.pdf")
  focus_holdout40_plots(holdout, theory, holdout_pdf,
                        out_png=diagnostic("06b_Creston_calibration_window_historical_comparison.png"))
  focus_precip_holdout_viewer(holdout, theory, diagnostic("06b_Creston_calibration_window_historical_comparison.html"))
  message("Evaluating historical precipitation agreement at different sample lengths.")
  size_tables <- file.path(data_dir, "Window_sensitivity")
  precip_size <- focus_creston_size(data_dir, size_tables)
  # Numerical historical sample-size scores are retained; no separate figure.
  # All 1/5/7-day transfers use the same paired split and selected-estimator bootstrap. Create their
  # selected coefficient ledger before production projections.
  anchor_early_duration_coefficients(root,data_dir,inputs)
  duration_transfer_pdf <- diagnostic("08_Duration_tau_transfer.pdf")
  focus_duration_tau_transfer(root,data_dir,duration_transfer_pdf)
  message("Screening every archived model's anchored central L-moment ratios before production projections.")
  archive_inputs<-inputs; archive_inputs$annual<-inputs$archive_annual
  archive_anchor<-anchor_inputs(root,data_dir,archive_inputs,expected_models=goat_archive_models())
  model_screen<-goat_screen_projection_models(archive_anchor,exclusion_dir)
  exclusion_ratio_pdf<-diagnostic("14a_Automatic_Lmoment_ratio_screen.pdf")
  exclusion_ratio_diagnostics(archive_anchor,theory,exclusion_dir,exclusion_ratio_pdf,
    diagnostic("14a_Automatic_Lmoment_ratio_screen.png"),screen=model_screen)
  exclusion_l1_pdf<-diagnostic("14b_All_model_heldout_L1_ranking.pdf")
  exclusion_l1_ranking(file.path(exclusion_dir,"All_models_Historical_heldout_L1.csv"),
    exclusion_dir,exclusion_l1_pdf,diagnostic("14b_All_model_heldout_L1_ranking.png"),
    excluded_models=model_screen$excluded)
  if(!length(model_screen$retained))stop("No models passed the automatic ratio screen. See Tables/Model_exclusion for every failed check; production projections were not fitted.")
  goat_set_main_models(model_screen$retained)
  inputs$annual<-goat_keep_main_rows(inputs$archive_annual)
  inputs$index<-goat_keep_main_rows(inputs$archive_index)
  goat_assert_members(inputs$annual); goat_assert_members(inputs$index)
  message("Assessing tau-scaled discharge and raw VIC ensemble heterogeneity for complete post-anchor windows (",
    homogeneity_settings$nsim," reference simulations; no H-based exclusions).")
  homogeneity <- goat_transferred_ensemble_homogeneity(archive_anchor,model_screen,homogeneity_dir,
    nsim=homogeneity_settings$nsim,seed=flow_settings$seed)
  stopifnot(setequal(goat_main_models(),model_screen$retained))
  homogeneity_pdf <- figure("15a_Ensemble_H1.pdf")
  homogeneity_detail_pdf <- diagnostic("15a_Ensemble_Hosking_Wallis.pdf")
  discordancy_pdf <- diagnostic("15b_Ensemble_member_discordancy.pdf")
  goat_homogeneity_plot_h1_clean(homogeneity,homogeneity_pdf)
  goat_homogeneity_plot_h(homogeneity,homogeneity_detail_pdf)
  goat_homogeneity_plot_discordancy(homogeneity,discordancy_pdf)
  sensitivity_pdf <- figure("16b_Fitted_low_flow_parameters.pdf")
  sensitivity_member_pdf <- diagnostic("16b_Individual_GCM_parameters.pdf")
  message("Fitting rolling low-flow parameters for all archived GCMs and observed/proxy sources.")
  goat_parameter_sensitivity(archive_anchor,file.path(tables_root,"Rolling_window_sensitivity"),sensitivity_pdf,
    individual_pdf=sensitivity_member_pdf)
  rm(archive_inputs,archive_anchor)
  message("Running production projections from the final ",goat_window_size()," observed Goat seasons with ",length(goat_main_models())," automatically retained models.")
  production <- anchor_run(root,data_dir,inputs,projection_dir,flow_settings)
  empirical_pdf <- diagnostic("09b_Observed_threshold_return_periods.pdf")
  anchor_review_thresholds(review_annual,production$scores,file.path(data_dir,"Observed_threshold_frequency"),empirical_pdf)
  trace_pdf <- diagnostic("04_Goat_flow_and_ratios.pdf")
  anchor_plot_panels(production,trace_pdf,c("L1","LCV","Lskewness","Lkurtosis"),
    c("L1 (m3/s)","L-CV","L-skewness","L-kurtosis"),"Anchored low-flow L-moment traces","overview",cases=c("Fixed","Changing"))
  moment_members_pdf <- diagnostic("04b_Individual_moment_traces.pdf")
  anchor_plot_panels(production,moment_members_pdf,c("L1","LCV","Lskewness","Lkurtosis"),
    c("L1 (m3/s)","L-CV","L-skewness","L-kurtosis"),"Anchored individual model L-moments","member",cases=c("Fixed","Changing"))
  parameter_pdf <- diagnostic("06e_Anchored_parameters.pdf")
  anchor_plot_panels(production,parameter_pdf,c("Location","Scale","Shape"),
    c("Parameter 1","Parameter 2","Parameter 3"),"Parameters (family-specific; see parameter key)","traces")
  duration_pdf <- figure("07_Duration_family_Mahalanobis.pdf")
  anchor_plot_duration(production,duration_pdf)
  shortfall_pdf <- figure("09_Rolling_shortfall_AEP.pdf")
  flow_pdf <- figure("10_Rolling_flow_quantiles.pdf")
  aep_metrics <- c("P_lt_0","P_lt_2.7","P_lt_3.7")
  aep_labels <- c("P(Q < 0)","P(Q < 2.7)","P(Q < 3.7)")
  flow_metrics <- c("Q05","Q50","Q95")
  flow_labels <- c("5th percentile (m3/s)","Median (m3/s)","95th percentile (m3/s)")
  anchor_plot_ensemble_overview(production,shortfall_pdf,aep_metrics,aep_labels,"Five-day September low-flow annual shortfall probabilities")
  anchor_plot_ensemble_overview(production,flow_pdf,flow_metrics,flow_labels,"Five-day September low-flow quantiles")
  individual_shortfall_pdf <- diagnostic("11_Individual_shortfall_traces.pdf")
  individual_flow_pdf <- diagnostic("12_Individual_flow_traces.pdf")
  anchor_plot_panels(production,individual_shortfall_pdf,aep_metrics,aep_labels,"Individual model annual shortfall probabilities","member")
  anchor_plot_panels(production,individual_flow_pdf,flow_metrics,flow_labels,"Individual model low-flow quantiles","member")
  projection_lmrd_pdf <- diagnostic("06c_Anchored_flow_LMRD.pdf")
  anchor_plot_lmrd(production,theory,projection_lmrd_pdf)
  comparison_pdf<-diagnostic("13_Changing_vs_L1_only_effect.pdf")
  anchor_plot_case_differences(production,comparison_pdf)
  manuscript_files <- c(map_pdf,obs_pdf,gof_gap_pdf,screen_file,optimized_file,shells_pdf,l1_pdf,
    duration_pdf,shortfall_pdf,flow_pdf,homogeneity_pdf,sensitivity_pdf)
  manuscript_titles <- c("Watershed and monthly hydrograph",
    "Observed rolling L-moment ratios and theoretical families",
    "GoF pairwise ranking agreement by Mahalanobis distance gap",
    "Common-record predictor comparison and selected precipitation transfer",
    "Optimized precipitation transfer calibration",
    focus_historical_topic,
    "Blocked held-out QDM L1 validation",
    "Distribution family chronology by low-flow metric",
    "Annual shortfall probabilities: all GCMs, fixed and changing ensembles, selected PDs",
    "Flow quantiles: all GCMs, fixed and changing ensembles, selected PDs",
    "Post-anchor H1 heterogeneity diagnostic: tau-scaled discharge and raw VIC",
    "Fitted low-flow parameters by rolling-window length and source")
  diagnostic_files <- c(gof_pdf,trace_pdf,moment_members_pdf,precip_pdf,trace_lmrd_pdf,holdout_pdf,
    projection_lmrd_pdf,parameter_pdf,duration_transfer_pdf,empirical_pdf,individual_shortfall_pdf,
    individual_flow_pdf,comparison_pdf,exclusion_ratio_pdf,exclusion_l1_pdf,homogeneity_detail_pdf,discordancy_pdf,sensitivity_member_pdf)
  diagnostic_titles <- c("Observed Mahalanobis and conventional GoF: mean ranks and pairwise rank agreement",
    "Anchored ensemble, observed and proxy L-moment traces",
    "Individual retained GCM L-moment uncertainty",
    "Raw August–September precipitation traces",
    "Raw precipitation L-moment ratio diagrams",
    "Historical precipitation comparison on shared seasons",
    "Anchored low-flow ratio trajectories and all theoretical curves",
    "Fitted distribution parameter traces",
    "Regularized split-period duration calibration",
    "Observed threshold return periods: count-based, Gringorten and fitted (2.7 and 3.7 m3/s)",
    "Individual retained GCM shortfall uncertainty",
    "Individual retained GCM quantile uncertainty",
    "Paired effect of changing family and shape beyond L1-only change",
    "Automatic projection ratio screening and theoretical families",
    "All-model held-out L1 ranking and ratio-screen exclusions",
    "Post-anchor Hosking-Wallis reference diagnostics: H1-H3 before and after screening",
    "Post-anchor member discordancy before and after screening",
    "Individual GCM fitted low-flow parameters by rolling-window length")
  all_files <- c(manuscript_files,diagnostic_files)
  stopifnot(!anyDuplicated(all_files),all(file.exists(all_files)),
    length(manuscript_files)==length(manuscript_titles),
    length(diagnostic_files)==length(diagnostic_titles))
  # Keep all previously generated standalone evidence, but only the main
  # figures enter the manuscript book. No hard-coded combined page count.
  page_count <- setNames(vapply(all_files,qpdf::pdf_length,integer(1L)),all_files)
  stopifnot(all(page_count>0L),
    all(page_count[c(moment_members_pdf,individual_shortfall_pdf,individual_flow_pdf)]==length(goat_main_models())),
    page_count[comparison_pdf]==2L,page_count[homogeneity_pdf]==1L,
    all(page_count[c(homogeneity_detail_pdf,discordancy_pdf)]==2L),
    page_count[sensitivity_pdf]==1L,
    page_count[sensitivity_member_pdf]==length(goat_archive_models()))
  book <- file.path(stage,"Goat_River_Focused_Figures.pdf")
  diagnostic_book <- file.path(stage,"Goat_River_Diagnostic_Figures.pdf")
  qpdf::pdf_combine(manuscript_files,output=book)
  qpdf::pdf_combine(diagnostic_files,output=diagnostic_book)
  relative <- function(x)substring(x,nchar(stage)+2L)
  index_for <- function(files,titles,category,combined_book){
    pages <- unname(page_count[files]); ends <- cumsum(pages)
    stopifnot(sum(pages)==qpdf::pdf_length(combined_book))
    data.frame(Figure=seq_along(files),Category=category,Topic=titles,
      FirstPage=ends-pages+1L,LastPage=ends,File=relative(files),
      Book=relative(combined_book),stringsAsFactors=FALSE)
  }
  manuscript_index <- index_for(manuscript_files,manuscript_titles,"Manuscript",book)
  diagnostic_index <- index_for(diagnostic_files,diagnostic_titles,"Diagnostic",diagnostic_book)
  utils::write.csv(rbind(manuscript_index,diagnostic_index),file.path(stage,"Figure_index.csv"),row.names=FALSE)
  utils::write.csv(manuscript_index,file.path(manuscript_plates,"Figure_index.csv"),row.names=FALSE)
  utils::write.csv(diagnostic_index,file.path(diagnostic_plates,"Figure_index.csv"),row.names=FALSE)
  # Explanations belong with the manuscript captions/methods, not over the
  # figure panels. These notes preserve the interpretation of every removed
  # annotation, and the exact conditional uncertainty and reference ledgers.
  writeLines(c("FIGURE CAPTION NOTES",
    focus_historical_caption_note,
    paste0("Figure 02d common-record predictor screen: ",focus_screen_split_label(screen),". ",goat_predictor_count()," predictors; all temperatures in Kelvin, daily mean calculated from Tmin/Tmax. Both panels use identical years, bootstrap draws and comparison covariance."),
    "The automatic projection ratio screen (14a) is diagnostic only; its numerical audit remains in Tables/Model_exclusion.",
    "Figure 02d compares all predictors and the selected precipitation transfer on identical complete water years and bootstrap draws. Figure 02e separately calibrates the selected predictor on its full paired record; later discharge is used to optimize coefficients there, not in Figure 02d. Neither is an untouched validation of a predictor chosen using the screen. The main rolling width, production calibration and projections are unchanged.",
    "Regularized tau coefficients are selected jointly from training bootstraps by minimum observed later-half Mahalanobis distance. Later observations therefore form part of calibration. Nested outer bootstraps repeat selection and share observed-year draws with the production anchor; no independent validation claim is made for these ratio-transfer scores.",
    sprintf("Production anchor: %d complete observed Goat seasons, %d–%d; fixed family %s.",
      length(production$anchor$years),min(production$anchor$years),production$anchor$end,production$anchor$family),
    "Years on rolling plots are the final years of the sampling windows, not individual-year distributions. See the actual annual year ledgers.",
    "Figure 02b recalculates the original GoF.R two-panel mean-family-rank and pairwise rank-agreement matrix using the calibration-sized windows. Eight criteria use the same observed windows; ties and invalid pairs are excluded separately. Agreement is descriptive, not proof of parent-family identification. See Tables/Historical_validation/Mahalanobis_GOF for the seven GOF scores, covariance, ranks, denominators, and references.",
    goat_window_label("Figure 09b compares observed count-based return periods (n/k), Gringorten plotting positions interpolated at thresholds, and the production fitted lower-tail return periods (1/F). Gringorten (1963), https://doi.org/10.1029/JZ068i003p00813; Hewa et al. (2007), section 3.2, Eq. (2), https://doi.org/10.1029/2006WR004913. No interpolation outside the observed discharge range and no filling calendar gaps. Zero-event windows are indicated separately. The full-record empirical values and exact 40-season window ledgers are in Tables/Historical_validation/Observed_threshold_frequency."),
    "Figure 01 uses the original satellite imagery and geographic plot extents; the common map legend identifies the station symbols, grid footprints and centres, watershed, streams and inset extent. The hydrograph compares raw monthly measured Goat and PNWNAmet VIC discharge, not QDM low-flow L1.",
    "Observed Goat is black; the purple Arrow proxy uses QDM bias-corrected L1 from Arrow Creek and ratio changes from observed Creston precipitation. Weather-driven VIC is orange-brown. The GCM ensemble and individual models use their designated figure colours.",
    "For the projection figures, solid curves show changing shape and family; dashed curves retain the anchor family and unit-mean shape. Both use identical evolving L1, so dimensional location and scale can still change in the fixed case.",
    "In manuscript Figures 09 and 10, fixed ensemble results are blue dashed with blue ribbons; changing ensemble results are warm red solid with red ribbons. Lighter model-specific colours pair each GCM's own lines and intervals, not an envelope or model-spread interval. Observed and proxy lines are drawn above the ensemble; distinctively coloured and patterned vertical reference lines identify the observed anchor, available proxy endpoints, start of SSP forcing, first complete post-anchor window and first complete SSP-only window. The key repeats the exact panel line styles.",
    "Aligned selected-PD strips in Figures 09 and 10 show the observed Goat, Arrow (QDM L1 with Creston precipitation ratios), weather VIC, retained GCMs and ensemble point-selected families, using the historical observed case and the projection changing case. All outcome metrics are checked for identical family selection. Observed and proxy rows are repeated in both panels and end at their respective available endpoints. Grey indicates no selected family for an available window; white indicates no window. The fixed case retains the observed-anchor family and standardized shape throughout.",
    "Ribbons show pointwise 2.5th–97.5th percentiles of successful bootstrap draws, not unconditional or simultaneous confidence coverage. Only existing available bands (minimum 400 successful draws) are drawn. All missing endpoint years, including the observed 1969 season, remain gaps in the rolling traces, ribbons and family chronology. Missing estimates and bands are not interpolated. Each GCM ribbon uses its own conditional intervals. Ensemble covariance and fits condition on every retained member and the ensemble average being admissible.",
    "Arrow and weather-driven VIC are distinct proxy simulations rather than additional measured Goat flow. Shorter overlaps and missing seasons are recorded in the year ledgers.",
    "Missing line segments or uncoloured family tiles denote unavailable or invalid estimates. Consult the fit and bootstrap audit tables.",
    "Figure 13 shows Changing minus Fixed, with bootstrap limits calculated from paired differences. Probabilities are expressed as percentage-point differences; quantile differences are in m3/s. The zero line indicates no incremental effect of changing shape or family.",
    "Family chronology records covariance-weighted nearest-family ranking for the changing distribution (1-, 5- and 7-day minima). The theory curves are preserved. Historical and future bootstrap ratio covariance is conditional on admissibility; accepted and rejected draw counts are exported. This is not a formal acceptance test or proof of true family changes.",
    "Parameter ribbons in the diagnostic book condition on the point-selected family. They and their traces break where the family changes, because parameter slots have family-specific meanings. Probability and flow-quantile ribbons retain all successfully fitted bootstrap families.",
    "Historical held-out QDM and Arrow validation is separate from production calibration. The shared Arrow/weather validation values are in Tables/Historical_validation/L1_evaluation/Shared_Arrow_weather_heldout_L1.csv.",
    "The automatic ratio screen checks all candidate models, both scenarios and all central projection windows; a failure under either scenario excludes the model from both production ensembles. L1 ranking and H/D are descriptive, not exclusion criteria.",
    "In diagnostic Figure 14a, grey shading denotes the population-inadmissible region; the dashed boundary is the general lower L-kurtosis bound. The full ratio triplet is checked. See Tables/Model_exclusion for all failure reasons.",
    "Manuscript Figure 15a shows only the conventional Hosking–Wallis H1 statistic for the retained tau-scaled discharge and raw VIC benchmark ensembles. H1 < 1 indicates acceptable homogeneity; 1 <= H1 < 2 indicates possible heterogeneity; H1 >= 2 indicates definite heterogeneity under the conventional reference criteria.",
    goat_window_label("Diagnostic Figure 15a preserves the full H1/H2/H3 panels before and after screening; diagnostic Figure 15b preserves member discordancy. The manuscript H1 figure uses only complete calibration-sized windows wholly after the observed anchor. Tau-scaled discharge uses the production ratio triplets and QDM L1 directly in lmomRFA::as.regdata (n=40); raw VIC is shown as a benchmark. Invalid candidate groups are not evaluated; no member is silently dropped. The shared observed anchor, estimated transfer factors, climate-model dependence and overlapping windows limit reference inference. Discordancy uses the numerical package reference cutoff; the complete ledgers and reference parameters are in Tables/Ensemble_homogeneity."),
    "Figure 16b compares all five distribution families for 15–55 complete source seasons and the primary calibration-sized window in the original compact three-source layout: measured Goat and post-1994 Arrow, PNWNAmet VIC, and individually fitted GCM traces under both SSPs (not averaged). Labelled individual GCM plates are in diagnostics. Width-specific anchors end at the final measured year; pre-anchor simulated estimates are retrospective. See Tables/Rolling_window_sensitivity for complete fits and calibration ledgers. PE3 parameters are mean, standard deviation and skewness.",
    "The historical Creston sample-size scores are retained as tables only. The observed threshold return-period and paired effect plots are diagnostics; the compact Observed_threshold_summary.csv provides the full-record and final-window comparison. The production width equals the paired training sample size; selected-coefficient and sampling uncertainty are propagated jointly.",
    "Historical validation and repetitive plots are retained in Figures/Diagnostic_Figures. The main report contains only Figures/Manuscript_Figures."),
    file.path(stage,"Figure_caption_notes.txt"))
  manuscript_pages <- sum(page_count[manuscript_files])
  diagnostic_pages <- sum(page_count[diagnostic_files])
  writeLines(capture.output(utils::sessionInfo()),file.path(stage,"R_session.txt"))
  if (managed_results) {
    results_lock(results_root,{
      # Reallocate at completion in case another completed run used the initial
      # timestamp. The new complete run is the only one retained in New.
      output_dir <- focus_timestamped_results(results_root)
      results_move(stage,output_dir)
      output_dir <- results_keep_latest(results_root,output_dir)
    })
  } else {
    results_move(stage,output_dir)
  }
  message("Saved ",manuscript_pages," manuscript pages and ",diagnostic_pages," diagnostic pages in ",output_dir)
  goat_zip_manuscript_figures(output_dir)
  invisible(normalizePath(output_dir))
}

# Parameter-only window sensitivity. This is a descriptive, full-coverage
# comparison, separate from the post-anchor production windows and family ranking.
# Each source uses its actual complete, paired flow/precipitation seasons.
# Use width-specific observed anchors and source-specific change factors.
# ============================================================================
# Window sensitivity and replot entry points
# ============================================================================
goat_parameter_sensitivity <- function(z,out,pdf,widths=sort(unique(c(seq(15L,55L,5L),goat_window_size()))),individual_pdf=NULL) {
  stopifnot(all(widths>=4L),!anyDuplicated(widths))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  obs <- z$obs[order(z$obs$Year),,drop=FALSE]
  stopifnot(nrow(obs)>=max(widths),!anyDuplicated(obs$Year),all(is.finite(obs$Min5)))
  observed <- setNames(obs$Min5,obs$Year)
  families <- c("GEV","GLO","GNO","PE3","GPA")
  moments <- function(v) anchor_lmom(matrix(as.numeric(v),nrow=1L))
  yrs <- function(v) sort(as.integer(names(v)))
  rows <- list(); calibration <- list(); beta <- goat_tau_beta(5L)
  add <- function(source,model,scenario,series,w,y,L1,tau,issue,fy=integer(),py=integer(),ay=integer()) {
    rows[[length(rows)+1L]] <<- data.frame(Source=source,Model=model,Scenario=scenario,Series=series,
      Width=w,StartYear=min(y),EndYear=max(y),Years=anchor_years(y),N=length(y),
      AnchorYears=anchor_years(ay),QDMFitYears=anchor_years(fy),PrecipFitYears=anchor_years(py),
      L1=as.numeric(L1),LCV=as.numeric(tau[1]),Lskewness=as.numeric(tau[2]),Lkurtosis=as.numeric(tau[3]),
      L2=as.numeric(L1*tau[1]),L3=as.numeric(L1*tau[1]*tau[2]),L4=as.numeric(L1*tau[1]*tau[3]),
      ValidLMRatios=!nzchar(issue),LMRatioIssue=issue,stringsAsFactors=FALSE)
  }
  for(w in widths) {
    ay <- tail(obs$Year,w); base <- moments(anchor_get(observed,ay)); bt <- base$tau[1L,]
    for(i in seq.int(w,nrow(obs))) {
      y <- obs$Year[seq.int(i-w+1L,i)]; a <- moments(anchor_get(observed,y))
      add("Observed","WSC 08NH004","observed","Measured Goat",w,y,a$L1,a$tau[1L,],lm_ratio_issue(a$tau[1L,]),ay=ay)
    }
    for(s in z$sources) {
      fy <- intersect(ay,yrs(s$flow)); py <- intersect(ay,yrs(s$precip))
      if(length(fy)<4L || length(py)<4L)stop("Insufficient calibration for ",s$Series," at width ",w)
      q <- anchor_get(s$flow,fy); g <- anchor_get(observed,fy)
      q0 <- mean(focus_qdm_values(q,g,q)); pr <- moments(anchor_get(s$precip,py))$tau[1L,]
      y <- sort(intersect(yrs(s$flow),yrs(s$precip)))
      calibration[[length(calibration)+1L]] <- data.frame(Source=s$Source,Model=s$Model,Scenario=s$Scenario,Series=s$Series,
        Width=w,AnchorStart=min(ay),AnchorEnd=max(ay),AnchorYears=anchor_years(ay),QDMFitN=length(fy),
        QDMFitYears=anchor_years(fy),PrecipFitN=length(py),PrecipFitYears=anchor_years(py),
        AnchorL1=base$L1,QDMReferenceMean=q0,Ratio=anchor_ratio_names,ObservedRatio=as.numeric(bt),
        SourcePrecipRatio=as.numeric(pr),Multiplier=as.numeric(beta),Transfer="Regularized anchored difference",stringsAsFactors=FALSE)
      if(length(y)<w)next
      for(i in seq.int(w,length(y))) {
        wy <- y[seq.int(i-w+1L,i)]
        # Actual source coverage, not artificial extensions or shortened windows.
        qt <- mean(focus_qdm_values(anchor_get(s$flow,wy),g,q))
        L1 <- base$L1*qt/q0
        pt <- moments(anchor_get(s$precip,wy))$tau[1L,]
        tau <- bt+beta*(pt-pr); tau[!is.finite(tau)] <- NA_real_
        issue <- lm_ratio_issue(tau)
        add(s$Source,s$Model,s$Scenario,s$Series,w,wy,L1,tau,issue,fy,py,ay)
      }
    }
  }
  d <- do.call(rbind,rows); rownames(d)<-NULL
  stopifnot(all(d$N==d$Width),!anyDuplicated(d[c("Series","Width","EndYear")]))
  # Fits of every candidate family, not just the selected family.
  # Raw observed sample ratios can exceed population bounds by sampling error.
  # Transported inadmissible targets are retained in the table but not fitted.
  fit <- do.call(rbind,lapply(families,function(f){
    v <- t(vapply(seq_len(nrow(d)),function(i){
      if(d$Source[i]!="Observed" && !d$ValidLMRatios[i])return(rep(NA_real_,3L))
      p <- goat$fit_family(c(L1=d$L1[i],L2=d$L2[i],L3=d$L3[i]),f)
      if(is.null(p))rep(NA_real_,3L)else as.numeric(p$para)
    },numeric(3L)))
    colnames(v)<-c("Location","Scale","Shape")
    data.frame(d[c("Source","Model","Scenario","Series","Width","StartYear","EndYear","N","Years","ValidLMRatios","LMRatioIssue")],
      Family=f,v,Estimable=apply(is.finite(v),1L,all),
      Parameter1=if(f=="PE3")"Mean"else"Location",Parameter2=if(f=="PE3")"Standard deviation"else"Scale",
      Parameter3=if(f=="PE3")"Skewness"else"Shape",stringsAsFactors=FALSE)
  }))
  rownames(fit)<-NULL
  fit$IncludedInProduction <- ifelse(fit$Source=="GCM",fit$Model%in%goat_main_models(),NA)
  stopifnot(!anyDuplicated(fit[c("Series","Width","EndYear","Family")]))
  utils::write.csv(d,file.path(out,"Rolling_parameter_moments.csv"),row.names=FALSE,na="")
  utils::write.csv(fit,file.path(out,"Rolling_parameter_fits.csv"),row.names=FALSE,na="")
  utils::write.csv(do.call(rbind,calibration),file.path(out,"Rolling_parameter_calibration.csv"),row.names=FALSE,na="")
  writeLines(c(paste0("Rolling five-day September low-flow distribution parameters: ",paste(widths,collapse=", ")," complete seasons."),
    "The final observed anchor contains w complete Goat seasons. Source-specific QDM and precipitation ratios are calibrated on the available matched years within that anchor,.",
    "For each complete source window, L1 = observed anchor L1 * mean(QDM source window)/mean(QDM source anchor); ratios = observed anchor ratios + selected regularized beta * (source precipitation window ratios-source precipitation anchor ratios). The same split-selected coefficient is used at every width; the observed/source reference windows retain the final w available seasons.",
    "Every plotted source window contains w actual seasons with both annual flow and precipitation. The observed series uses w complete measured Goat seasons. Dates may be nonconsecutive where observations are missing. No shortened windows, extrapolation, or filling of gaps.",
    "Arrow uses Arrow Creek low-flow QDM calibrated to measured Goat and Creston precipitation for the ratios. PNWNAmet and each GCM use their own precipitation and routed flow. Pre-1994 source estimates are retrospective comparisons using the final anchor, not independent validation. Source-window ledgers can differ from the production anchor-plus-future ledgers near 1994.",
    "The manuscript plate groups measured Goat and post-1994 Arrow, PNWNAmet, and individual GCMs side by side. All nine archived GCMs are drawn as separate curves (not averaged); their individual labelled plates are diagnostics. All available Arrow estimates, including retrospective estimates, remain in the tables. Model screening is unchanged.",
    "All five candidate families are fitted directly to L1, L2, L3. L-kurtosis is retained for ratio admissibility, not used as a fourth fitting constraint. PE3 parameter slots mean mean, standard deviation, skewness. Other families use location, scale, shape. Invalid transported ratios and failed fits are gaps; no clipping. Observed sample estimates are retained for direct fit where possible.",
    "This parameter-only diagnostic does not require family ranking, H simulation or bootstrap uncertainty. The primary production width equals the early-half calibration sample size; the additional widths show sensitivity of fitted parameters."),file.path(out,"Parameter_sensitivity_methods.txt"))
  goat_plot_parameter_sensitivity(fit,pdf,widths)
  if(!is.null(individual_pdf))goat_plot_parameter_sensitivity_individual(fit,individual_pdf,widths)
  invisible(fit)
}

# Compact parameter-sensitivity overview in the original Figure 8 layout.
# Each family/parameter has the same vertical scale across all three source groups.
# The GCM group draws each archived member separately (no ensemble averaging).
goat_plot_parameter_sensitivity <- function(d,path,widths=sort(unique(c(seq(15L,55L,5L),goat_window_size())))) {
  families <- c("GEV","GLO","GNO","PE3","GPA")
  terms <- c("Location","Scale","Shape")
  stopifnot(all(c("Source","Model","Scenario","Series","Width","EndYear","Family",terms)%in%names(d)),
    !anyDuplicated(d[c("Series","Width","EndYear","Family")]),
    setequal(d$Width,widths),setequal(d$Family,families),
    setequal(d$Source,c("Observed","Arrow","Weather","GCM")),
    setequal(d$Model[d$Source=="GCM"],goat_archive_models()))
  palette <- stats::setNames(c("#A1433B","#AD7434","#8D873C","#527B4C","#3B807A",
                              "#316A8A","#4C6897","#756292","#975B83"),seq(15L,55L,5L))
  palette[as.character(goat_window_size())] <- "#222222"
  palette <- palette[as.character(widths)]
  stopifnot(!anyNA(palette))
  linetypes <- c(observed="solid",station="32",weather="solid",ssp245="solid",ssp585="42")
  last_gauge <- max(d$EndYear[d$Source=="Observed"])
  # As in the original compact figure, use Arrow only as the post-gauge
  # extension in this plot. Retrospective Arrow fits remain in the CSVs.
  d <- d[d$Source!="Arrow" | d$EndYear>last_gauge,,drop=FALSE]
  groups <- list(c("Observed","Arrow"),"Weather","GCM")
  xlimits <- lapply(groups,function(g)range(d$EndYear[d$Source%in%g]))
  stopifnot(all(vapply(xlimits,function(x)all(is.finite(x))&&diff(x)>0,logical(1L))))
  ticks <- list(unique(c(xlimits[[1L]][1L],last_gauge,xlimits[[1L]][2L])),
    xlimits[[2L]],unique(c(xlimits[[3L]][1L],2020L,2060L,xlimits[[3L]][2L])))
  ink <- "#313131"; muted <- "#5B5B5B"; grid <- "#E5E5E5"
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  paper_pdf(path,width=17.5,height=10.6,pointsize=11)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::par(mar=rep(0,4),oma=rep(0,4),xaxs="i",yaxs="i",family=paper_font(),fg=ink)
  graphics::plot.new(); graphics::plot.window(xlim=c(0,1),ylim=c(0,1))
  label <- function(x,y,txt,size=1,bold=FALSE,adj=0,col=ink) {
    graphics::text(x,y,txt,adj=c(adj,.5),cex=size,font=if(bold)2L else 1L,col=col)
  }
  label(.025,.960,"Fitted low-flow parameters",1.18,TRUE)
  label(.026,.878,"Seasons per window",.94,TRUE)
  for (i in seq_along(widths)) {
    x <- .171+(i-1)*.080
    graphics::segments(x,.878,x+.025,.878,col=palette[i],lwd=2)
    label(x+.030,.878,as.character(widths[i]),.95)
  }
  graphics::segments(.026,.852,.986,.852,col="#D3D3D3")
  left_col <- c(.064,.385,.706); col_width <- .277
  strip_start <- c(0,.355,.561); strip_end <- c(.320,.525,1)
  xcoord <- function(x,k,left,right) (x-xlimits[[k]][1L])/diff(xlimits[[k]])*(right-left)+left
  for(j in seq_along(terms)) {
    l <- left_col[j]
    label(l,.823,terms[j],1.14,TRUE)
    for(k in seq_along(groups)) {
      centre <- l+col_width*(strip_start[k]+strip_end[k])/2
      label(centre,.790,c("Goat / Arrow","PNWNAmet VIC","GCM-driven VIC")[k],.81,FALSE,.5)
    }
  }
  tops <- seq(.763,.285,length.out=5L); height <- .095
  for(i in seq_along(families)) {
    top <- tops[i]; bot <- top-height
    label(.010,(top+bot)/2,families[i],.96,TRUE)
    family_rows <- d[d$Family==families[i],,drop=FALSE]
    for(j in seq_along(terms)) {
      label(left_col[j]+.004,top+.013,paste0("(",letters[(i-1L)*3L+j],")"),.76,TRUE,col=muted)
      if(families[i]=="PE3")label(left_col[j]+col_width/2,top+.013,
        c("Mean","Standard deviation","Skewness")[j],.85,TRUE,.5)
      metric <- terms[j]
      vals <- family_rows[[metric]]; vals <- vals[is.finite(vals)]
      lim <- if(length(vals))range(vals)else c(0,1)
      pad <- max(diff(lim)*.055,1e-4)
      lim <- lim+c(-pad,pad)
      ycoord <- function(v) bot+(v-lim[1L])/diff(lim)*height
      yt <- pretty(lim,n=3L); yt <- yt[yt>=lim[1L]&yt<=lim[2L]]
      label(left_col[j]-.005,ycoord(yt),format(yt,trim=TRUE,digits=3),.77,adj=1,col=muted)
      for(k in seq_along(groups)) {
        left <- left_col[j]+col_width*strip_start[k]
        right <- left_col[j]+col_width*strip_end[k]
        graphics::segments(left,ycoord(yt),right,ycoord(yt),col=grid,lwd=.58)
        graphics::segments(left,bot,right,bot,col="#C4C4C4",lwd=.6)
        if(k==1L && last_gauge>=xlimits[[k]][1L] && last_gauge<=xlimits[[k]][2L]) {
          mark <- xcoord(last_gauge,k,left,right)
          graphics::segments(mark,bot,mark,top,lty=3,col="#AAAAAA",lwd=.8)
        }
        a <- family_rows[family_rows$Source%in%groups[[k]],,drop=FALSE]
        xx <- seq.int(xlimits[[k]][1L],xlimits[[k]][2L])
        px <- xcoord(xx,k,left,right)
        # Split by the complete source identity and width, not only by SSP.
        # Reindex by calendar year: NA fits and missing years break every line.
        traces <- split(a,interaction(a$Series,a$Width,drop=TRUE))
        for(v in traces) {
          stopifnot(!anyDuplicated(v$EndYear),length(unique(v$Scenario))==1L,
            length(unique(v$Width))==1L)
          w <- v$Width[1L]; scenario <- as.character(v$Scenario[1L])
          stopifnot(scenario%in%names(linetypes))
          yy <- v[[metric]][match(xx,v$EndYear)]
          yy[!is.finite(yy)] <- NA_real_
          col <- grDevices::adjustcolor(palette[as.character(w)],alpha.f=if(k==3L).48 else .90)
          lw <- if(k==3L) {if(w==goat_window_size()).85 else .55} else {if(w==goat_window_size())1.25 else .70}
          graphics::lines(px,ycoord(yy),col=col,lty=linetypes[scenario],lwd=lw,lend="round")
          good <- which(is.finite(yy))
          isolated <- good[!((good-1L)%in%good)&!((good+1L)%in%good)]
          if(length(isolated))graphics::points(px[isolated],ycoord(yy[isolated]),col=col,pch=16,cex=.25)
        }
        if(i==length(families)) {
          xt <- ticks[[k]]; xt <- xt[xt>=xlimits[[k]][1L]&xt<=xlimits[[k]][2L]]
          xp <- xcoord(xt,k,left,right)
          graphics::segments(xp,bot,xp,bot-.004,col="#909090",lwd=.65)
          for(q in seq_along(xt)) {
            align <- if(xt[q]==xlimits[[k]][1L])0 else if(xt[q]==xlimits[[k]][2L])1 else .5
            label(xp[q],bot-.016,as.character(xt[q]),.74,adj=align,col=muted)
          }
        }
      }
    }
  }
  label(.51,.139,"Window-end year",.96,TRUE,.5)
  graphics::segments(.026,.117,.986,.117,col="#D3D3D3")
  label(.026,.087,"Goat / Arrow",.91,TRUE)
  graphics::segments(.118,.087,.140,.087,lwd=1.5,col=ink,lty=1)
  label(.146,.087,"Goat observed",.88)
  graphics::segments(.245,.087,.267,.087,lwd=1.5,col=ink,lty="32")
  label(.273,.087,"Arrow QDM + Creston",.88)
  label(.026,.055,"PNWNAmet VIC",.91,TRUE)
  label(.118,.055,"Weather-driven VIC",.88)
  label(.475,.087,"GCM-driven VIC (individual models)",.91,TRUE)
  graphics::segments(.475,.055,.497,.055,lwd=1.5,col=ink,lty=1)
  label(.503,.055,"SSP2-4.5",.88)
  graphics::segments(.582,.055,.604,.055,lwd=1.5,col=ink,lty="42")
  label(.610,.055,"SSP5-8.5",.88)
  invisible(path)
}

# Detailed labelled GCM pages remain in diagnostics, not the manuscript.
goat_plot_parameter_sensitivity_individual <- function(d,path,widths=sort(unique(c(seq(15L,55L,5L),goat_window_size())))) {
  families <- c("GEV","GLO","GNO","PE3","GPA"); terms <- c("Location","Scale","Shape")
  palette <- setNames(c("#A1433B","#AD7434","#8D873C","#527B4C","#3B807A","#316A8A","#4C6897","#756292","#975B83"),seq(15L,55L,5L))
  palette[as.character(goat_window_size())] <- "#222222"
  palette <- palette[as.character(widths)]
  stopifnot(!anyNA(palette))
  # One readable 5 x 3 plate per GCM. Colour is width; line type is SSP.
  groups <- lapply(goat_archive_models(),function(m)list(title=m,sources="GCM",models=m,
      scenarios=c("ssp245","ssp585"),labels=c("SSP2-4.5","SSP5-8.5")))
  paper_pdf(path,width=14.5,height=11.6,pointsize=11)
  on.exit(grDevices::dev.off(),add=TRUE)
  for(gr in groups) {
    z <- d[d$Source%in%gr$sources,,drop=FALSE]
    if(!is.null(gr$models))z<-z[z$Model%in%gr$models,,drop=FALSE]
    stopifnot(nrow(z)>0L)
    xr <- range(z$EndYear); xx<-seq.int(xr[1L],xr[2L]); ticks<-pretty(xr,n=5L)
    ticks<-ticks[ticks>=xr[1L]&ticks<=xr[2L]]
    graphics::layout(matrix(c(1:15,16L,16L,16L),ncol=3L,byrow=TRUE),heights=c(rep(1,5L),.48))
    graphics::par(oma=c(.1,.1,3.1,.1),mar=c(1.9,4.0,1.55,.8),mgp=c(2.1,.60,0),tcl=-.2,
      family=paper_font(),bty="l")
    for(i in seq_along(families))for(j in seq_along(terms)) {
      a<-z[z$Family==families[i],,drop=FALSE]; values<-a[[terms[j]]]; values<-values[is.finite(values)]
      lim<-if(length(values))range(values)else c(0,1)
      if(diff(lim)<=0)lim<-lim+c(-.05,.05)*max(1,abs(lim[1L]))
      lim<-lim+c(-.045,.045)*diff(lim); yt<-pretty(lim,n=3L); yt<-yt[yt>=lim[1L]&yt<=lim[2L]]
      graphics::plot(NA_real_,NA_real_,type="n",xlim=xr,ylim=lim,xlab="",ylab="",axes=FALSE,xaxs="i",yaxs="i")
      graphics::abline(h=yt,col="#EAEAEA",lwd=.65)
      graphics::axis(1,at=ticks,labels=if(i==length(families))ticks else FALSE,cex.axis=.82)
      graphics::axis(2,at=yt,las=1,cex.axis=.82);graphics::box(bty="l",lwd=.65)
      if(j==1L)graphics::mtext(families[i],2,line=2.55,font=2,cex=.95)
      if(i==1L)graphics::mtext(terms[j],3,line=.32,font=2,cex=1.08)
      if(i==4L)graphics::mtext(c("Mean","Standard deviation","Skewness")[j],3,line=.10,cex=.83)
      for(k in seq_along(gr$scenarios))for(w in widths){
        b<-a[a$Scenario==gr$scenarios[k]&a$Width==w,,drop=FALSE]
        stopifnot(!anyDuplicated(b$EndYear))
        yy<-b[[terms[j]]][match(xx,b$EndYear)]
        graphics::lines(xx,yy,col=palette[as.character(w)],lty=k,lwd=if(w==goat_window_size())1.85 else 1.1)
        good<-which(is.finite(yy)); isolated<-good[!((good-1L)%in%good)&!((good+1L)%in%good)]
        if(length(isolated))graphics::points(xx[isolated],yy[isolated],col=palette[as.character(w)],pch=16,cex=.35)
      }
      if(i==length(families))graphics::mtext("Window-end year",1,line=1.22,cex=.82)
    }
    paper_legend_panel()
    graphics::legend(.5,.73,legend=as.character(widths),title="Seasons per window",col=palette,lty=1,
      lwd=ifelse(widths==goat_window_size(),1.85,1.1),ncol=length(widths),bty="n",xjust=.5,yjust=.5,cex=.92)
    graphics::legend(.5,.16,legend=gr$labels,col="grey20",lty=seq_along(gr$labels),lwd=1.25,
      ncol=length(gr$labels),xjust=.5,yjust=.5,bty="n",cex=.9)
    graphics::mtext(paste("Fitted low-flow parameters —",gr$title),3,outer=TRUE,line=.9,font=2,cex=1.2)
  }
  invisible(path)
}

# The observed threshold figure is supplementary. Export an immediately usable
# compact table in addition to the complete annual and rolling tables.
goat_threshold_summary <- function(d,out) {
  end <- max(d$EndYear[d$Sample==goat_window_label("Rolling 40 seasons")])
  a<-d[d$Sample=="Full record"|(d$Sample==goat_window_label("Rolling 40 seasons")&d$EndYear==end),,drop=FALSE]
  a$Sample[a$Sample==goat_window_label("Rolling 40 seasons")]<-goat_window_label("Final observed 40 seasons")
  keep<-c("Sample","StartYear","EndYear","N","Threshold_m3s","Shortfalls","Empirical_probability",
    "Empirical_probability_lower95","Empirical_probability_upper95",
    "Empirical_return_period_years","Gringorten_probability","Gringorten_return_period_years",
    "Fitted_family","Fitted_probability","Fitted_return_period_years","Fitted_probability_lower95",
    "Fitted_probability_upper95","Empirical_status","Gringorten_status")
  stopifnot(nrow(a)==4L,all(keep%in%names(a)))
  utils::write.csv(a[keep],file.path(out,"Observed_threshold_summary.csv"),row.names=FALSE,na="")
  invisible(a)
}

# Replot only the historical comparison and refresh the manuscript book/ZIP.
# Reuse the saved calibration bootstrap bank and archived annual inputs; no refits or downloads.
goat_replot_historical <- function(results_dir) {
  results_dir <- normalizePath(results_dir,mustWork=TRUE)
  goat_tau_restore(results_dir)
  if(!requireNamespace("qpdf",quietly=TRUE))stop("Install qpdf to refresh the manuscript figure book.")
  index_path <- file.path(results_dir,"Figure_index.csv")
  i <- utils::read.csv(index_path,stringsAsFactors=FALSE,check.names=FALSE)
  file_name <- "03_Historical_ellipsoid_traces.pdf"
  hit <- which(i$Category=="Manuscript" & basename(i$File)==file_name)
  stopifnot(length(hit)==1L,all(file.exists(file.path(results_dir,i$File))))
  main_index <- file.path(results_dir,"Figures","Manuscript_Figures","Figure_index.csv")
  old_fig <- file.path(results_dir,i$File[hit])
  book <- file.path(results_dir,i$Book[hit])
  notes <- file.path(results_dir,"Figure_caption_notes.txt")
  stopifnot(file.exists(main_index),file.exists(book),qpdf::pdf_length(old_fig)==1L)
  work <- tempfile(".historical_replot_",tmpdir=results_dir);dir.create(work)
  committed <- FALSE
  on.exit(if(committed)unlink(work,recursive=TRUE),add=TRUE)
  pdf <- file.path(work,file_name)
  focus_ellipsoids(file.path(results_dir,"Tables","Historical_validation"),pdf)
  stopifnot(qpdf::pdf_length(pdf)==1L)
  i$Topic[hit] <- focus_historical_topic
  j <- i[i$Category=="Manuscript",,drop=FALSE]
  paths <- file.path(results_dir,j$File)
  paths[basename(j$File)==file_name] <- pdf
  page_count <- vapply(paths,qpdf::pdf_length,integer(1L))
  stopifnot(all(page_count==j$LastPage-j$FirstPage+1L))
  book_new <- file.path(work,"Manuscript_book.pdf")
  qpdf::pdf_combine(paths,output=book_new)
  stopifnot(qpdf::pdf_length(book_new)==sum(page_count))
  index_new <- file.path(work,"Figure_index.csv")
  main_new <- file.path(work,"Manuscript_index.csv")
  utils::write.csv(j,main_new,row.names=FALSE)
  src <- c(pdf,book_new,index_new,main_new)
  target <- c(old_fig,book,index_path,main_index)
  utils::write.csv(i,index_new,row.names=FALSE)
  if(file.exists(notes)) {
    txt <- readLines(notes,warn=FALSE)
    txt <- txt[!startsWith(txt,"Figure 03 compares nominal 95% joint L-moment ratio regions")]
    new_notes <- file.path(work,"Figure_caption_notes.txt")
    writeLines(c(txt,focus_historical_caption_note),new_notes)
    src <- c(src,new_notes);target <- c(target,notes)
  }
  backup <- file.path(work,paste0("previous_",seq_along(src)))
  staged <- published <- rep(FALSE,length(src))
  tryCatch({
    for(k in seq_along(src)) {
      if(!file.rename(target[k],backup[k]))stop("Cannot stage prior output: ",target[k])
      staged[k] <- TRUE
      if(!file.rename(src[k],target[k]))stop("Cannot publish revised output: ",target[k])
      published[k] <- TRUE
    }
    committed <- TRUE
  },finally={
    if(!committed)for(k in rev(seq_along(src))) {
      if(published[k])file.rename(target[k],src[k])
      if(staged[k]&&!file.rename(backup[k],target[k]))warning("Cannot restore ",target[k],"; backup at ",backup[k])
    }
  })
  unlink(sub("[.]pdf$",".png",old_fig))
  message("Updated ",old_fig," and the manuscript figure book (no production refits).")
  goat_zip_manuscript_figures(results_dir)
  invisible(results_dir)
}

focus_cli <- function(args=commandArgs(trailingOnly=TRUE)) {
  if(any(startsWith(args,"--replot-historical="))) {
    if(length(args)!=1L)stop("Use --replot-historical=completed_results_directory by itself.")
    return(goat_replot_historical(substring(args[1L],nchar("--replot-historical=")+1L)))
  }
  if(length(args)==1L && args=="--covariance-self-test")return(goat_admissible_covariance_self_test())
  if(length(args)==1L && args=="--predictor-self-test")return(goat_predictor_self_test())
  if(length(args)==1L && args=="--tau-self-test")return(goat_tau_self_test())
  observed_replot<-startsWith(args,"--replot-observed=")
  if(any(observed_replot)){
    if(length(args)!=1L)stop("Use --replot-observed=completed_results_directory by itself.",call.=FALSE)
    path<-substring(args[1L],nchar("--replot-observed=")+1L)
    if(!nzchar(path))stop("Supply the completed results directory.",call.=FALSE)
    return(anchor_replot_observed_review(path))
  }
  map_replot<-startsWith(args,"--replot-map=")
  if(any(map_replot)){
    if(length(args)!=1L)stop("Use --replot-map=completed_results_directory by itself.",call.=FALSE)
    path<-substring(args[1L],nchar("--replot-map=")+1L)
    if(!nzchar(path))stop("Supply the completed results directory.",call.=FALSE)
    return(anchor_replot_map(path))
  }
  replot<-startsWith(args,"--replot-ensemble=")
  if(any(replot)){
    if(length(args)!=1L)stop("Use --replot-ensemble=completed_results_directory by itself.",call.=FALSE)
    path<-substring(args[1L],nchar("--replot-ensemble=")+1L)
    if(!nzchar(path))stop("Supply the completed results directory.",call.=FALSE)
    return(anchor_replot_ensemble(path))
  }
  if(any(args %in% c("--help","-h"))) {
    cat("Rscript analysis.R [study_inputs_directory] [--out=directory]\n",
        "  [--flow-bootstrap=2000] [--flow-seed=20261209] [--flow-cores=2]\n",
        "  [--homogeneity-sims=2000]\n",
        "  Rscript analysis.R --tau-self-test (regularized bootstrap checks, no study inputs)\n",
        "  Rscript analysis.R --predictor-self-test (Kelvin, Tmin/Tmax-derived daily mean and all four predictor families, synthetic data only)\n",
        "  Rscript analysis.R --replot-historical=completed_results_directory (historical pooled ratios and H1; refresh figure, book and ZIP; no production refits)\n",
        "  Rscript analysis.R --replot-ensemble=completed_results_directory (figures only; no refitting)\n",
        "  Rscript analysis.R --replot-map=completed_results_directory (cached map and monthly hydrograph only)\n",
        "  Rscript analysis.R --replot-observed=completed_results_directory (GoF and threshold comparison, no projection refits)\n",
        "Read-only input cache (default): ./study_inputs.\n",
        "Run your existing get_data.R input downloader first only if a source is missing.\n",
        paste0("Version: ",GOAT_ANALYSIS_VERSION,". All archived models are evaluated before the automatic projection filter.\n"),
        "Predictor screen: 312 candidates; Kelvin temperatures, daily mean derived from Tmin/Tmax.\n",
        "Outputs: Results/New/Results_YYYYMMDD_HHMMSS with separate manuscript and diagnostic PDF books and Tables.\n",
        "Figures/Manuscript_Figures and Figures/Diagnostic_Figures contain standalone figures; Figure_index.csv records category, path and book page numbers.\n",
        "Full runs and --replot-historical automatically replace ~/Downloads/Goat_River_Manuscript_Figures.zip (figures and predictor CSVs) after successful publication.\n",
        "Previous timestamped runs move to Results/Old after successful publication.\n",
        "Interrupted runs are retained under Results/Old/Interrupted.\n",
        "An explicit --out overrides automatic results rotation.\n",
        "Production: final calibration-sized observed window anchors L1, ratios and fixed family; both cases share evolving L1.\n",
        "Flow bands: pointwise 2.5th-97.5th percentiles of valid fitted draws; 2000 requested resamples. All production bootstrap and homogeneity simulation counts are fixed at 2000.\n",
        "Environment alternatives: GOAT_FLOW_SEED, GOAT_FLOW_CORES. Any supplied GOAT_FLOW_BOOTSTRAPS or GOAT_HOMOGENEITY_SIMS must equal 2000.\n",
        "At least 400 valid draws are required for a band; failed draws and conditional interpretation are reported.\n",
        "Includes observed, weather and each GCM's own uncertainty; fixed shape is dashed and changing shape is solid.\n",
        "Manuscript Figures 09/10 show model-specific ribbons, distinct ensemble case colours, reference dates and aligned observed, proxy, individual and ensemble selected-PD tiles.\n",
        "Individual production PDFs contain one page per automatically retained model; every archived model remains in historical evaluation.\n",
        "Tables/Projection contains ledgers, estimates, uncertainty and Covariance_audit/Regional_covariance_checks/Regional_covariance_blocks CSVs.\n",
        "Historical and future bootstrap ratio covariance uses only admissible triplets; regional covariance uses a common member mask.\n",
        "All regional within/cross-member blocks use identical joint draws; their weighted sum is checked against covariance of the ensemble mean.\n",
        "Parameter intervals condition on the point-selected family; common quantile/probability intervals can include different families.\n",
        "Tables/Historical_validation contains training-only predictor test scores, split-selected calibration scores and separate L1 held-out diagnostics.\n",
        "Tables/Model_exclusion reports the automatic ratio screen for every archived model, failed checks/years, production weights and held-out L1 ranks.\n",
        "Paired full-minus-L1-only probability and flow differences are in Rolling_anchored_case_differences.csv and Figure 13.\n",
        goat_window_label("Tables/Ensemble_homogeneity and Figures 15a/b report H1/H2/H3 and member discordancy only for complete 40-season windows wholly after the observed anchor.\n"),
        "Both scenarios and cohorts share eligible endpoints; exact source-year overlap and exclusion reasons are in Homogeneity_window_eligibility.csv.\n",
        "H and D are direct lmomRFA::as.regdata / regtst outputs on tau-scaled discharge ratios; raw VIC uses regsamlmu. No H-based model exclusion.\n",
        "Transported targets share the anchor: reference diagnostics only, not nominal independent-sample tests.\n",
        "Figure 16b is the compact three-source parameter comparison; individual GCM plates are diagnostics. Widths 15–55, width-specific final observed anchors. Complete fits and ledgers are in Tables/Rolling_window_sensitivity.\n",
        "Observed threshold frequencies and paired effects are diagnostics; their numerical tables remain available.\n",
        "Arrow, weather and GCM L1 use last-window matched QDM calibration and relative change from the common anchor.\n",
        "The normal full run retains precipitation shape transfer and all theoretical families; no full-QDM shape benchmarking. Optional RANN speeds family selection.\n",
        "Figure font: Latin Modern Roman 10; GOAT_PAPER_FONT can override the detected local family.\n",
        "No data will be downloaded or silently refreshed.\n",sep="")
    return(invisible(NULL))
  }
  if(any(args=="--fresh"))stop("--fresh belongs to the input downloader.")
  prefixes <- c(out="--out=",boot="--flow-bootstrap=",seed="--flow-seed=",cores="--flow-cores=",homogeneity="--homogeneity-sims=")
  marked <- rep(FALSE,length(args))
  value <- setNames(vector("list",length(prefixes)),names(prefixes))
  for(nm in names(prefixes)) {
    hit <- startsWith(args,prefixes[[nm]])
    if(sum(hit)>1L)stop("Repeated ",prefixes[[nm]]," argument.")
    if(any(hit)) {
      value[[nm]] <- substring(args[hit],nchar(prefixes[[nm]])+1L)
      if(!nzchar(value[[nm]]))stop("Empty ",prefixes[[nm]]," argument.")
    }
    marked <- marked|hit
  }
  path <- args[!marked]
  if(length(path)>1L || any(startsWith(path,"--")))
    stop("Invalid arguments; use Rscript analysis.R --help.")
  run_goat_focused_manuscript(if(length(path))path else NULL,value$out,
    flow_bootstraps=value$boot,flow_seed=value$seed,flow_cores=value$cores,homogeneity_sims=value$homogeneity)
}


# Window labels are generated from the actual early-half calibration count.
# File names omit the count so one run cannot advertise an obsolete width.
# ============================================================================
# Regularized calibration and joint bootstrap
# ============================================================================
goat_window_label <- function(x) {
  initialized <- exists("goat_tau_state",inherits=TRUE) &&
    exists("width",goat_tau_state,inherits=FALSE)
  width <- if(initialized)as.character(goat_window_size()) else "calibration-sized"
  x <- gsub("(?<![0-9])40(?=[ -](?:season|year)| (?:complete|available|consecutive|observed|shared|calendar))",
            width,x,perl=TRUE)
  x <- gsub("n=40(?![0-9])",paste0("n=",width),x,perl=TRUE)
  if(!initialized)x <- gsub("calibration-sized-season","calibration-sized",x,fixed=TRUE)
  x
}



# Regularized, bootstrap-selected precipitation-to-discharge ratio transfer.
# The later half selects the coefficient vector; its fit is calibration, not
# independent validation. All three coefficients are selected jointly.
if(!exists("goat_tau_state",inherits=FALSE))goat_tau_state <- new.env(parent=emptyenv())
goat_tau_ratio_names <- c("LCV","Lskewness","Lkurtosis")

goat_tau_indices <- function(n, B, seed) {
  stopifnot(length(n)==1L, n>=4L, length(B)==1L, B>=1L,
            is.finite(seed), seed>=0, seed<.Machine$integer.max)
  had <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if(had) old <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  on.exit(if(had) assign(".Random.seed",old,envir=.GlobalEnv) else
    if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
      rm(".Random.seed",envir=.GlobalEnv), add=TRUE)
  set.seed(as.integer(seed))
  matrix(sample.int(n,n*B,replace=TRUE),nrow=B,byrow=TRUE)
}

goat_tau_lmom <- local({
  cache <- new.env(parent=emptyenv())
  function(x) {
    x <- as.matrix(x)
    if(!is.numeric(x) || ncol(x)<4L || any(!is.finite(x)))
      stop("The tau calculation requires complete finite annual samples.")
    n <- ncol(x); key <- as.character(n)
    if(!exists(key,cache,inherits=FALSE)) {
      rank <- seq_len(n)-1L
      pwm <- vapply(0:3,function(k)choose(rank,k)/(n*choose(n-1L,k)),numeric(n))
      cache[[key]] <- cbind(pwm[,1L],2*pwm[,2L]-pwm[,1L],
        6*pwm[,3L]-6*pwm[,2L]+pwm[,1L],
        20*pwm[,4L]-30*pwm[,3L]+12*pwm[,2L]-pwm[,1L])
    }
    ordered <- t(vapply(seq_len(nrow(x)),function(i)sort.int(x[i,],method="quick"),numeric(n)))
    L <- ordered %*% cache[[key]]
    tau <- cbind(L[,2L]/L[,1L],L[,3L]/L[,2L],L[,4L]/L[,2L])
    tau[!is.finite(tau)] <- NA_real_
    colnames(tau) <- goat_tau_ratio_names
    list(L=L,tau=tau)
  }
})

goat_tau_stats <- function(x) {
  out <- goat$ms_shape_stats(as.numeric(x))
  list(center=stats::setNames(as.numeric(out$tau),goat_tau_ratio_names),
       cov=unname(out$S))
}

goat_tau_regularized_beta <- function(q, p, variance, lambda=1) {
  q <- as.matrix(q); p <- as.matrix(p)
  if(!identical(dim(q),dim(p)) || ncol(q)!=3L || length(variance)!=3L ||
     any(!is.finite(variance)) || any(variance<0) ||
     length(lambda)!=1L || !is.finite(lambda) || lambda<=0)
    stop("Invalid regularized tau coefficient inputs.")
  denominator <- sweep(p*p,2L,lambda*as.numeric(variance),"+")
  out <- q*p/denominator
  out[!is.finite(out)] <- NA_real_
  colnames(out) <- goat_tau_ratio_names
  out
}

goat_tau_cov <- function(x, allowed, minimum=4L) {
  x <- as.matrix(x)
  stopifnot(is.numeric(x), is.logical(allowed), length(allowed)==nrow(x))
  good <- !is.na(allowed) & allowed & rowSums(is.finite(x))==ncol(x)
  missing <- matrix(NA_real_,ncol(x),ncol(x))
  if(sum(good)<minimum) return(missing)
  S <- stats::cov(x[good,,drop=FALSE])
  if(any(!is.finite(S))) missing else (S+t(S))/2
}

goat_tau_select <- function(p_train,q_train,p_late,q_late,
                            candidates=GOAT_RESAMPLES,
                            lambda=1,seed=20261211L,candidate_indices=NULL,
                            keep_candidates=TRUE) {
  p_train <- as.numeric(p_train); q_train <- as.numeric(q_train)
  p_late <- as.numeric(p_late); q_late <- as.numeric(q_late)
  if(length(p_train)!=length(q_train) || length(p_late)!=length(q_late) ||
     min(length(p_train),length(p_late))<4L ||
     any(!is.finite(c(p_train,q_train,p_late,q_late))) ||
     any(c(p_train,q_train,p_late,q_late)<0))
    stop("Coefficient selection needs paired, complete, nonnegative annual samples in each half.")
  candidates <- as.integer(candidates)
  if(length(candidates)!=1L || is.na(candidates) || candidates<1L)
    stop("At least one bootstrap coefficient candidate is required.")
  p0 <- goat_tau_stats(p_train)
  q0 <- goat_tau_lmom(matrix(q_train,nrow=1L))$tau[1L,]
  p1 <- goat_tau_lmom(matrix(p_late,nrow=1L))$tau[1L,]
  q1 <- goat_tau_stats(q_late)
  if(any(!is.finite(c(q0,p1))))stop("Undefined calibration L-moment ratio.")
  metric <- chol(q1$cov)
  if(is.null(candidate_indices)) {
    indices <- goat_tau_indices(length(p_train),candidates,seed)
  } else {
    indices <- as.matrix(candidate_indices)
    if(!identical(dim(indices),c(candidates,length(p_train))) ||
       anyNA(indices) || any(indices!=as.integer(indices)) ||
       any(indices<1L | indices>length(p_train)))
      stop("Invalid paired bootstrap candidate indices.")
  }
  ps <- goat_tau_lmom(matrix(p_train[indices],nrow=candidates))$tau
  qs <- goat_tau_lmom(matrix(q_train[indices],nrow=candidates))$tau
  variance <- diag(p0$cov)
  beta <- goat_tau_regularized_beta(qs,ps,variance,lambda)
  prediction <- sweep(sweep(beta,2L,p1-p0$center,"*"),2L,q0,"+")
  finite <- rowSums(is.finite(beta))==3L & rowSums(is.finite(prediction))==3L
  admissible <- finite & focus_flow_ratio_valid(prediction)
  issue <- NULL
  if(keep_candidates) {
    issue <- rep("Undefined regularized coefficient or prediction",candidates)
    if(any(finite))issue[finite] <- apply(prediction[finite,,drop=FALSE],1L,lm_ratio_issue)
  }
  distance2 <- rep(NA_real_,candidates)
  if(any(admissible)) {
    difference <- sweep(prediction[admissible,,drop=FALSE],2L,q1$center,"-")
    standardized <- backsolve(metric,t(difference),transpose=TRUE)
    distance2[admissible] <- colSums(standardized*standardized)
  }
  eligible <- admissible & is.finite(distance2)
  if(!any(eligible))stop("No finite admissible regularized bootstrap candidate was available.")
  eligible_ids <- which(eligible)
  best <- eligible_ids[which.min(distance2[eligible_ids])]
  central_beta <- goat_tau_regularized_beta(matrix(q0,nrow=1L),
    matrix(p0$center,nrow=1L),variance,lambda)[1L,]
  audit <- if(keep_candidates) data.frame(Candidate=seq_len(candidates),
    BootstrapP2=ps[,1L],BootstrapP3=ps[,2L],BootstrapP4=ps[,3L],
    BootstrapQ2=qs[,1L],BootstrapQ3=qs[,2L],BootstrapQ4=qs[,3L],
    Beta2=beta[,1L],Beta3=beta[,2L],Beta4=beta[,3L],
    Pred2=prediction[,1L],Pred3=prediction[,2L],Pred4=prediction[,3L],
    MahalanobisSquared=distance2,Mahalanobis=sqrt(distance2),Finite=finite,
    Admissible=admissible,LMRatioIssue=issue,Selected=seq_len(candidates)==best) else NULL
  list(beta=stats::setNames(beta[best,],goat_tau_ratio_names),
    prediction=stats::setNames(prediction[best,],goat_tau_ratio_names),
    q_train=stats::setNames(q0,goat_tau_ratio_names),p_train=p0$center,
    p_late=stats::setNames(p1,goat_tau_ratio_names),q_late=q1$center,
    train_p_variance=stats::setNames(variance,goat_tau_ratio_names),
    metric_cov=q1$cov,selected_index=best,distance=sqrt(distance2[best]),
    central_beta=central_beta,lambda=lambda,
    candidate_count=candidates,finite_candidates=sum(finite),
    admissible_candidates=sum(eligible),candidates=audit,
    selected_training_indices=as.integer(indices[best,]))
}

goat_tau_evaluate <- function(annual,B=GOAT_RESAMPLES,
                              candidates=GOAT_RESAMPLES,lambda=1,
                              seed=20261211L,outer_indices=NULL,progress=TRUE) {
  annual <- as.data.frame(annual)
  needed <- c("Year","Goat","P_08_09")
  if(!all(needed%in%names(annual)))stop("Paired calibration requires Year, Goat and P_08_09.")
  annual <- annual[order(annual$Year),needed,drop=FALSE]
  rownames(annual) <- NULL
  if(anyDuplicated(annual$Year) || anyNA(annual$Year) || nrow(annual)<10L ||
     any(!is.finite(as.matrix(annual))) || any(annual$Goat<0) || any(annual$P_08_09<0))
    stop("Invalid complete paired annual calibration record.")
  B <- as.integer(B); candidates <- as.integer(candidates)
  if(length(B)!=1L || is.na(B) || B<4L || length(candidates)!=1L ||
     is.na(candidates) || candidates<1L)stop("Invalid nested bootstrap counts.")
  ntrain <- as.integer(ceiling(nrow(annual)/2))
  train <- seq_len(ntrain); late <- seq.int(ntrain+1L,nrow(annual))
  nlate <- length(late)
  if(max(annual$Year[train])>=min(annual$Year[late]))stop("Nonchronological calibration split.")
  p0 <- annual$P_08_09[train];q0 <- annual$Goat[train]
  p1 <- annual$P_08_09[late];q1 <- annual$Goat[late]
  point <- goat_tau_select(p0,q0,p1,q1,candidates,lambda,seed,keep_candidates=TRUE)
  if(is.null(outer_indices)) {
    ti <- goat_tau_indices(ntrain,B,seed+101L)
    li <- goat_tau_indices(nlate,B,seed+211L)
    bootstrap_design <- "Paired annual resampling independently within each chronological half"
  } else {
    ti <- as.matrix(outer_indices$train);li <- as.matrix(outer_indices$test)
    check <- function(x,n)identical(dim(x),c(B,n)) && !anyNA(x) &&
      all(x==as.integer(x)) && all(x>=1L & x<=n)
    if(!check(ti,ntrain)||!check(li,nlate))stop("Invalid outer paired calibration indices.")
    bootstrap_design <- if(!is.null(outer_indices$description))
      as.character(outer_indices$description) else "Caller-supplied paired annual resampling within each half"
  }
  new_matrix <- function()matrix(NA_real_,B,3L,dimnames=list(NULL,goat_tau_ratio_names))
  beta <- prediction <- observed <- stationary <- train_precip <- late_precip <- new_matrix()
  selected <- rep(NA_integer_,B);distance <- rep(NA_real_,B)
  finite_candidates <- admissible_candidates <- rep(NA_integer_,B)
  failure <- rep("",B);variances <- new_matrix()
  selected_training_indices <- matrix(NA_integer_,B,ntrain)
  started <- proc.time()[3L];last_update <- started
  for(b in seq_len(B)) {
    # The same year indices resample precipitation and discharge within a half.
    pt <- p0[ti[b,]];qt <- q0[ti[b,]];pl <- p1[li[b,]];ql <- q1[li[b,]]
    stationary[b,] <- goat_tau_lmom(matrix(qt,nrow=1L))$tau[1L,]
    observed[b,] <- goat_tau_lmom(matrix(ql,nrow=1L))$tau[1L,]
    train_precip[b,] <- goat_tau_lmom(matrix(pt,nrow=1L))$tau[1L,]
    late_precip[b,] <- goat_tau_lmom(matrix(pl,nrow=1L))$tau[1L,]
    fitted <- tryCatch(goat_tau_select(pt,qt,pl,ql,candidates,lambda,
      seed=seed+1009L+b*7919L,keep_candidates=FALSE),error=function(e)e)
    if(inherits(fitted,"error")) {
      failure[b] <- conditionMessage(fitted)
    } else {
      beta[b,] <- fitted$beta;prediction[b,] <- fitted$prediction
      variances[b,] <- fitted$train_p_variance
      selected[b] <- fitted$selected_index;distance[b] <- fitted$distance
      finite_candidates[b] <- fitted$finite_candidates
      admissible_candidates[b] <- fitted$admissible_candidates
      selected_training_indices[b,] <- ti[b,fitted$selected_training_indices]
    }
    now <- proc.time()[3L]
    if(progress && (b==B || now-last_update>=30)) {
      message("Regularized split-period bootstrap: ",b,"/",B,
        " outer samples; ",sum(nzchar(failure[seq_len(b)]))," failed selections.")
      last_update <- now
    }
  }
  finite <- rowSums(is.finite(prediction))==3L
  issue <- rep("Estimator failed",B)
  if(any(finite))issue[finite] <- apply(prediction[finite,,drop=FALSE],1L,lm_ratio_issue)
  admissible <- finite & !nzchar(issue)
  diagnostics <- data.frame(Bootstrap=seq_len(B),SelectedCandidate=selected,
    Distance=distance,CandidateCount=candidates,FiniteCandidates=finite_candidates,
    AdmissibleCandidates=admissible_candidates,FinitePrediction=finite,
    AdmissiblePrediction=admissible,Failure=failure,LMRatioIssue=issue)
  # All transferred-ratio uncertainty uses the same admissible prediction rows.
  # The two comparison samples retain their own ratio eligibility; the paired
  # residual also requires an admissible observed triplet.
  observed_ok <- focus_flow_ratio_valid(observed)
  stationary_ok <- focus_flow_ratio_valid(stationary)
  covariance <- list(prediction=goat_tau_cov(prediction,admissible),
    observed=point$metric_cov,observed_empirical=goat_tau_cov(observed,observed_ok),
    stationary=goat_tau_cov(stationary,stationary_ok),
    coefficient=goat_tau_cov(beta,admissible),
    residual=goat_tau_cov(prediction-observed,admissible & observed_ok))
  list(point=point,beta=point$beta,beta_draws=beta,
    prediction_draws=prediction,observed_draws=observed,stationary_draws=stationary,
    train_precip_draws=train_precip,late_precip_draws=late_precip,
    variance_draws=variances,covariance=covariance,diagnostics=diagnostics,
    annual=annual,train_indices=train,test_indices=late,
    train_years=annual$Year[train],test_years=annual$Year[late],
    train_year_draws=matrix(annual$Year[train][ti],nrow=B),
    test_year_draws=matrix(annual$Year[late][li],nrow=B),
    train_position_draws=ti,test_position_draws=li,
    year_draws=list(train=rbind(annual$Year[train],matrix(annual$Year[train][ti],nrow=B)),
      late=rbind(annual$Year[late],matrix(annual$Year[late][li],nrow=B))),
    selected_training_year_draws=matrix(annual$Year[train][selected_training_indices],nrow=B),
    ntrain=ntrain,ntest=nlate,
    settings=list(B=B,candidates=candidates,lambda=lambda,seed=seed,
      ratio_covariance_policy=GOAT_RATIO_COVARIANCE_POLICY,
      bootstrap_design=bootstrap_design,selection_metric="Observed later-half exact empirical-bootstrap/delta covariance",
      uncertainty_scope="Nested sampling and bootstrap coefficient selection; later-period calibration fit",
      independent_validation=FALSE),elapsed_seconds=unname(proc.time()[3L]-started))
}

goat_tau_cached_evaluation <- function(annual,B=GOAT_RESAMPLES,candidates=GOAT_RESAMPLES,lambda=1,
                                       seed=20261211L,progress=TRUE) {
  settings <- list(B=as.integer(B),candidates=as.integer(candidates),lambda=lambda,seed=seed,
    ratio_covariance_policy=GOAT_RATIO_COVARIANCE_POLICY)
  if(exists("fit",goat_tau_state,inherits=FALSE) &&
     identical(goat_tau_state$fit$annual,annual[c("Year","Goat","P_08_09")]) &&
     identical(goat_tau_state$cache_settings,settings) &&
     identical(goat_tau_state$fit$settings[names(settings)],settings))return(goat_tau_state$fit)
  fit <- goat_tau_evaluate(annual,B,candidates,lambda,seed,progress=progress)
  goat_tau_state$fit <- fit
  goat_tau_state$cache_settings <- settings
  fit
}

goat_tau_scores <- function(fit,directions=historical$ms_hist_regional_directions()) {
  point <- fit$point
  reference <- historical$ms_ratio_region(point$q_late,fit$covariance$observed)
  if(is.null(reference))stop("Observed later-period covariance is not positive definite.")
  centres <- list(point$q_late,point$prediction,point$q_train)
  covariances <- list(fit$covariance$observed,fit$covariance$prediction,fit$covariance$stationary)
  ids <- c("GOAT_OBS","P_08_09","GOAT_STATIONARY")
  labels <- c("Observed Goat","Aug–Sep precipitation transfer","Stationary early Goat")
  types <- c("observed","climate","stationary")
  rows <- lapply(seq_along(ids),function(i) {
    centre <- centres[[i]];S <- covariances[[i]]
    region <- historical$ms_ratio_region(centre,S)
    if(is.null(region))stop("Insufficient nonsingular bootstrap uncertainty for ",labels[i],".")
    geom <- historical$ms_hist_regional_overlap(reference,region,directions)
    distance <- sqrt(stats::mahalanobis(centre,point$q_late,fit$covariance$observed))
    k <- if(i==2L)point$beta else rep(NA_real_,3L)
    data.frame(Stage="Later-period calibration",PredictorID=ids[i],Predictor=labels[i],Type=types[i],
      Variable=if(i==2L)"P"else NA_character_,NTrain=if(i==1L)NA_integer_ else fit$ntrain,
      NTarget=fit$ntest,NEstimate=if(i==3L)fit$ntrain else fit$ntest,
      Rho2=k[1L],Rho3=k[2L],Rho4=k[3L],Pred2=centre[1L],Pred3=centre[2L],Pred4=centre[3L],
      Obs2=point$q_late[1L],Obs3=point$q_late[2L],Obs4=point$q_late[3L],
      Cov22=S[1L,1L],Cov23=S[1L,2L],Cov24=S[1L,3L],Cov33=S[2L,2L],Cov34=S[2L,3L],Cov44=S[3L,3L],
      PassBasicDischargeBounds=!nzchar(lm_ratio_issue(centre)),LMRatioIssue=lm_ratio_issue(centre),
      SourceLMRatioIssue=if(i==2L)lm_ratio_issue(point$p_late)else "",
      Distance=distance,Jaccard50=geom$jaccard[1L],Jaccard95=geom$jaccard[2L],
      TargetMeasure50=geom$observed_volume[1L],TargetMeasure95=geom$observed_volume[2L],
      EstimateMeasure50=geom$other_volume[1L],EstimateMeasure95=geom$other_volume[2L],
      Intersection50=geom$intersection[1L],Intersection95=geom$intersection[2L],
      Union50=geom$union[1L],Union95=geom$union[2L],
      IndependentValidation=FALSE,BootstrapSelections=fit$settings$B,
      AdmissibleBootstrapDraws=if(i==2L)sum(fit$diagnostics$AdmissiblePrediction) else if(i==3L)sum(focus_flow_ratio_valid(fit$stationary_draws)) else NA_integer_,
      RejectedBootstrapDraws=if(i==2L)sum(!fit$diagnostics$AdmissiblePrediction) else if(i==3L)sum(!focus_flow_ratio_valid(fit$stationary_draws)) else NA_integer_,
      FailedBootstrapSelections=sum(nzchar(fit$diagnostics$Failure)),row.names=NULL)
  })
  out <- do.call(rbind,rows);stationary <- out[out$Type=="stationary",]
  out$GainVsStationaryJ50 <- out$Jaccard50-stationary$Jaccard50
  out$GainVsStationaryJ95 <- out$Jaccard95-stationary$Jaccard95
  out$GainVsStationaryDistance <- stationary$Distance-out$Distance
  out$StartYear <- min(fit$test_years);out$EndYear <- max(fit$test_years)
  out
}

goat_tau_write_evaluation <- function(fit,out) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write <- function(x,name)utils::write.csv(x,file.path(out,name),row.names=FALSE,na="")
  point <- fit$point
  selected <- data.frame(Ratio=goat_tau_ratio_names,Multiplier=point$beta,
    UnselectedRegularized=point$central_beta,TrainGoat=point$q_train,TrainPrecip=point$p_train,
    LaterGoat=point$q_late,LaterPrecip=point$p_late,Prediction=point$prediction,
    PrecipVariance=point$train_p_variance,Lambda=fit$settings$lambda,
    SelectedBootstrap=point$selected_index,SelectionDistance=point$distance,
    CandidateCount=point$candidate_count,FiniteCandidates=point$finite_candidates,
    AdmissibleCandidates=point$admissible_candidates,
    FitN=fit$ntrain,TestN=fit$ntest,FitYears=paste(fit$train_years,collapse=" "),
    SelectionYears=paste(fit$test_years,collapse=" "),IndependentValidation=FALSE)
  write(selected,"Regularized_tau_selected_coefficients.csv")
  write(point$candidates,"Regularized_tau_coefficient_candidates.csv")
  write(fit$diagnostics,"Regularized_tau_bootstrap_selection_diagnostics.csv")
  draw_names <- function(x,prefix) {
    x <- as.data.frame(x);names(x) <- paste0(prefix,2:4);x
  }
  draws <- cbind(fit$diagnostics,draw_names(fit$beta_draws,"Beta"),
    draw_names(fit$prediction_draws,"Prediction"),draw_names(fit$observed_draws,"Observed"),
    draw_names(fit$stationary_draws,"Stationary"),draw_names(fit$train_precip_draws,"TrainPrecip"),
    draw_names(fit$late_precip_draws,"LaterPrecip"),draw_names(fit$variance_draws,"PrecipVariance"))
  connection <- gzfile(file.path(out,"Regularized_tau_bootstrap_draws.csv.gz"),"wt")
  tryCatch(utils::write.csv(draws,connection,row.names=FALSE,na=""),finally=close(connection))
  covariance <- do.call(rbind,lapply(names(fit$covariance),function(name) {
    S <- fit$covariance[[name]]
    data.frame(Estimate=name,Row=rep(goat_tau_ratio_names,each=3L),
      Column=rep(goat_tau_ratio_names,3L),Covariance=as.vector(t(S)))
  }))
  write(covariance,"Regularized_tau_covariances.csv")
  ledger <- rbind(data.frame(Bootstrap=rep(seq_len(fit$settings$B),each=fit$ntrain),
    Half="Training",Position=rep(seq_len(fit$ntrain),fit$settings$B),Year=as.vector(t(fit$train_year_draws))),
    data.frame(Bootstrap=rep(seq_len(fit$settings$B),each=fit$ntest),Half="Selection",
      Position=rep(seq_len(fit$ntest),fit$settings$B),Year=as.vector(t(fit$test_year_draws))))
  connection <- gzfile(file.path(out,"Regularized_tau_bootstrap_years.csv.gz"),"wt")
  tryCatch(utils::write.csv(ledger,connection,row.names=FALSE),finally=close(connection))
  saveRDS(fit,file.path(out,"Regularized_tau_bootstrap.rds"),compress="gzip")
  writeLines(c(
    "REGULARIZED TAU TRANSFER AND SPLIT-PERIOD CALIBRATION",
    sprintf("Complete paired seasons are split chronologically into %d training and %d selection seasons. The main rolling-window size is the training sample size, counted in complete seasons.",fit$ntrain,fit$ntest),
    "For each ratio r, beta_r = tau_Q,training,r * tau_P,training,r / (tau_P,training,r^2 + lambda * Var_bootstrap(tau_P,training,r)). Lambda is fixed at 1; it is not chosen on the later half.",
    "The precipitation variance is the existing exact empirical-bootstrap L-moment covariance transformed to ratios by the delta method. It is recomputed inside each outer bootstrap sample.",
    "Paired training-year bootstrap samples produce joint coefficient triplets. Candidate predictions retain the empirical training anchors: tau_Q,predicted = tau_Q,training + beta * (tau_P,later - tau_P,training).",
    "The final coefficient triplet is the single admissible bootstrap candidate with minimum 3D Mahalanobis distance to the observed later-half triplet. Every candidate uses the same observed later-half covariance. Ties use the first candidate in reproducible generation order.",
    "The later observed discharge selects the coefficient. The resulting later-period fit is calibration and must not be described as independent held-out validation.",
    "Outer bootstraps resample precipitation and discharge together within each half, repeat candidate generation and selection, and recompute the predicted triplet. This includes training-anchor, precipitation, coefficient-selection and later-period sampling uncertainty without adding covariance matrices.",
    fit$settings$bootstrap_design,
    "Predictive and coefficient covariance use only admissible selected-estimator triplets. Rejected draws are counted and not replaced. Failure rates and all candidate admissibility flags are exported; no numerical denominator floor, covariance jitter, or clipped ratio is used.",
    "Observed comparison ellipsoids and the selection metric use the same exact empirical-bootstrap/delta covariance. Empirical outer-bootstrap observed and paired residual covariance use their corresponding admissibility masks and are exported for audit.",
    "Nominal 50% and 95% ellipsoids use chi-squared quantiles with three degrees of freedom. Nested bootstrap resampling does not establish exact coverage or independent predictive performance.",
    sprintf("Outer bootstrap samples: %d; candidates per selection: %d; seed: %d; failed outer selections: %d.",fit$settings$B,fit$settings$candidates,fit$settings$seed,sum(nzchar(fit$diagnostics$Failure)))),
    file.path(out,"Regularized_tau_methods.txt"))
  invisible(selected)
}





# Shared calibration state and coherent uncertainty for the selected transfer.
goat_window_size <- function() {
  w <- goat_tau_state$width
  if(length(w)!=1L || !is.finite(w) || w<4L || w!=as.integer(w))
    stop("The paired chronological calibration must be initialized before rolling analysis.")
  as.integer(w)
}

goat_tau_beta <- function(day=5L) {
  fit <- goat_tau_state$fits[[as.character(day)]]
  if(is.null(fit) || length(fit$beta)!=3L || any(!is.finite(fit$beta)))
    stop("Missing selected regularized coefficient for the ",day,"-day metric.")
  as.numeric(fit$beta)
}

goat_tau_initialize <- function(root,settings,candidates=GOAT_RESAMPLES) {
  stopifnot(isTRUE(settings$B==GOAT_RESAMPLES))
  candidates <- goat_production_resamples(candidates,"Coefficient candidate count")
  a <- focused_observed$observed_paired_seasons(root)
  duration <- anchor_september(root,"08NH004")
  i <- match(a$Year,duration$Year)
  if(anyNA(i) || max(abs(a$Goat-duration$Min5[i]))>1e-9)
    stop("The paired calibration and approved September-duration records disagree.")
  duration <- duration[i,,drop=FALSE]
  duration$P_08_09 <- a$P_08_09
  goat_tau_state$annual <- a
  goat_tau_state$duration_annual <- duration
  goat_tau_state$width <- as.integer(ceiling(nrow(a)/2))
  goat_tau_state$settings <- c(settings,list(candidates=as.integer(candidates),lambda=1))
  # All durations use exactly the same outer paired years. Inner candidate
  # generation is reproducible and has the same fixed size in every fit.
  message("Regularized tau calibration: ",nrow(a)," paired seasons; ",
    goat_window_size()," training and ",nrow(a)-goat_window_size(),
    " selection seasons. Main rolling width: ",goat_window_size()," complete seasons.")
  main <- goat_tau_evaluate(a,B=settings$B,candidates=candidates,lambda=1,
    seed=settings$seed,progress=TRUE)
  outer <- list(train=main$train_position_draws,test=main$test_position_draws)
  fits <- list(`5`=main)
  for(day in c(1L,7L)) {
    message("Regularized coefficient selection for ",day,"-day minima.")
    d <- data.frame(Year=a$Year,Goat=duration[[paste0("Min",day)]],P_08_09=a$P_08_09)
    fits[[as.character(day)]] <- goat_tau_evaluate(d,B=settings$B,
      candidates=candidates,lambda=1,seed=settings$seed,
      outer_indices=outer,progress=TRUE)
  }
  goat_tau_state$fits <- fits
  goat_tau_state$fit <- main
  goat_tau_state$cache_settings <- list(B=as.integer(settings$B),
    candidates=as.integer(candidates),lambda=1,seed=settings$seed,
    ratio_covariance_policy=GOAT_RATIO_COVARIANCE_POLICY)
  invisible(main)
}

# Bootstrap row zero is the original data. Subsequent rows reuse the paired
# early/later observed draws. Restricting the same multiplicities to overlapping
# windows gives variable counts; padding is explicit and is never source data.
goat_tau_projection_draw_ledgers <- function(ledgers,B,seed) {
  fit <- goat_tau_state$fits[["5"]]
  if(is.null(fit) || fit$settings$B!=B)stop("Projection and calibration bootstrap counts differ.")
  core <- cbind(fit$year_draws$train,fit$year_draws$late)
  if(nrow(core)!=B+1L)stop("Misaligned calibration bootstrap bank.")
  core_years <- sort(unique(c(fit$train_years,fit$test_years)))
  extra <- lapply(ledgers,function(y)as.integer(y[!y%in%core_years]))
  nonempty <- lengths(extra)>0L
  extra_ix <- if(any(nonempty))anchor_draw_ledgers(extra[nonempty],B,seed) else list()
  result <- lapply(names(ledgers),function(id) {
    years <- as.integer(ledgers[[id]])
    if(!length(years) || anyNA(years) || anyDuplicated(years))stop("Invalid projection year ledger: ",id)
    rows <- lapply(seq_len(B+1L),function(b) {
      if(b==1L)return(years)
      observed <- core[b,core[b,]%in%years]
      more <- if(id%in%names(extra_ix))extra_ix[[id]][b,] else integer()
      c(observed,more)
    })
    N <- lengths(rows)
    z <- matrix(NA_integer_,nrow=B+1L,ncol=max(1L,N))
    for(b in seq_along(rows))if(N[b])z[b,seq_len(N[b])] <- rows[[b]]
    z
  })
  names(result) <- names(ledgers)
  result
}

goat_tau_projection_matrix <- function(v,year_matrix) {
  y <- as.matrix(year_matrix)
  if(!is.numeric(y) || any(!is.na(y)&(!is.finite(y)|y!=as.integer(y))))
    stop("Invalid resampled year matrix.")
  z <- matrix(NA_real_,nrow=nrow(y),ncol=ncol(y))
  used <- !is.na(y)
  values <- as.numeric(v[as.character(y[used])])
  if(any(!is.finite(values)))stop("A real year in the projection ledger has missing source data.")
  z[used] <- values
  z
}

goat_tau_projection_moments <- function(x) {
  x <- as.matrix(x)
  if(!is.numeric(x) || any(is.infinite(x)))stop("Invalid padded annual sample.")
  n <- rowSums(!is.na(x))
  L1 <- rep(NA_real_,nrow(x))
  tau <- matrix(NA_real_,nrow(x),3L,dimnames=list(NULL,anchor_ratio_names))
  # Group equal counts to retain the fast vectorized moment calculation.
  for(k in unique(n[n>=4L])) {
    at <- which(n==k)
    complete <- t(vapply(at,function(i)x[i,!is.na(x[i,])],numeric(k)))
    m <- anchor_lmom(complete)
    L1[at] <- m$L1;tau[at,] <- m$tau
  }
  list(L1=L1,tau=tau,N=n)
}

goat_tau_projection_qdm_batch <- function(target,observed_reference,model_reference) {
  a <- as.matrix(target);b <- as.matrix(observed_reference);c <- as.matrix(model_reference)
  if(nrow(a)!=nrow(b) || nrow(a)!=nrow(c))stop("QDM bootstrap rows are not aligned.")
  if(min(ncol(a),ncol(b),ncol(c))<4L)return(rep(NA_real_,nrow(a)))
  if(!anyNA(a) && !anyNA(b) && !anyNA(c))
    return(focus_flow_qdm_batch(a,b,c))
  vapply(seq_len(nrow(a)),function(i) {
    x <- a[i,!is.na(a[i,])];o <- b[i,!is.na(b[i,])];m <- c[i,!is.na(c[i,])]
    if(min(length(x),length(o),length(m))<4L ||
       any(!is.finite(c(x,o,m))) || any(m<=0))return(NA_real_)
    tryCatch(mean(focus_qdm_values(x,o,m)),error=function(e)NA_real_)
  },numeric(1))
}

goat_tau_projection_beta <- function(day,ix,settings,endpoint) {
  fit <- goat_tau_state$fits[[as.character(day)]]
  if(is.null(fit) || fit$settings$B!=settings$B)
    stop("Selected coefficient bank is missing or has a different bootstrap size.")
  rbind(as.numeric(fit$beta),fit$beta_draws)
}

# Retrospective transfer diagnostics also use the final selected coefficient.
# Their annual-source samples are re-used jointly with the same observed bank;
# they are descriptive calibration comparisons, never an independent test.
goat_tau_cross_transfer <- function(precip,flow,weather=NULL) {
  common <- sort(intersect(flow$Year[flow$Series=="Observed"],precip$Year[precip$Series=="Observed"]))
  mid <- length(common)%/%2L
  if(mid<5L)stop("Insufficient common seasons for the retrospective comparison.")
  early <- head(common,mid);late <- tail(common,length(common)-mid)
  value <- function(d,id,y) {
    z <- d[d$Series==id,,drop=FALSE]
    if(anyDuplicated(z$Year))stop("Duplicate annual source years.")
    x <- setNames(as.numeric(z$Value),z$Year)
    if(any(!is.finite(x[as.character(y)])))stop("Incomplete retrospective source.")
    x
  }
  fit <- goat_tau_state$fits[["5"]];B <- fit$settings$B
  ix <- goat_tau_projection_draw_ledgers(list(early=early,late=late),B,fit$settings$seed+811L)
  q <- value(flow,"Observed",common);p <- value(precip,"Observed",common)
  q0 <- goat_tau_projection_moments(goat_tau_projection_matrix(q,ix$early))
  q1 <- goat_tau_projection_moments(goat_tau_projection_matrix(q,ix$late))
  reference <- historical$ms_ratio_moments(anchor_get(q,late))
  target <- historical$ms_ratio_region(reference$center,reference$cov)
  dirs <- historical$ms_hist_regional_directions()
  beta <- rbind(fit$beta,fit$beta_draws)
  score <- function(method,series,model,scenario,member,tau,S,n=length(late),draws=NULL) {
    region <- historical$ms_ratio_region(tau,S)
    J <- if(is.null(region))c(NA_real_,NA_real_) else
      historical$ms_hist_regional_overlap(target,region,dirs)$jaccard
    data.frame(Series=series,Model=model,Scenario=scenario,Realization=member,Method=method,
      N=length(late),First=min(late),Last=max(late),SourceN=n,
      LCV=tau[1],Lskew=tau[2],Lkurt=tau[3],Cov22=S[1,1],Cov23=S[1,2],Cov24=S[1,3],
      Cov33=S[2,2],Cov34=S[2,3],Cov44=S[3,3],
      Admissible=!nzchar(lm_ratio_issue(tau)),LMRatioIssue=lm_ratio_issue(tau),
      BootstrapRequested=if(is.null(draws))NA_integer_ else nrow(draws)-1L,
      BootstrapAdmissible=if(is.null(draws))NA_integer_ else sum(focus_flow_ratio_valid(draws[-1L,,drop=FALSE])),
      BootstrapRejected=if(is.null(draws))NA_integer_ else sum(!focus_flow_ratio_valid(draws[-1L,,drop=FALSE])),
      J50=J[1],J95=J[2],D=sqrt(stats::mahalanobis(tau,reference$center,reference$cov)),
      Evaluation="Retrospective selected-coefficient calibration comparison",
      IndependentValidation=FALSE,row.names=NULL)
  }
  transfer <- function(v,indices) {
    p0 <- goat_tau_projection_moments(goat_tau_projection_matrix(v,indices$early))$tau
    p1 <- goat_tau_projection_moments(goat_tau_projection_matrix(v,indices$late))$tau
    q0$tau+beta*(p1-p0)
  }
  predicted <- transfer(p,ix)
  rows <- list(score("Observed Goat","Observed","Observed","Observed","",reference$center,reference$cov),
    score("Stationary Goat","Stationary","Stationary","historical","",q0$tau[1,],anchor_cov(q0$tau),length(early),draws=q0$tau),
    score("Observed precipitation transfer","Creston","Creston","Observed","",predicted[1,],anchor_cov(predicted),draws=predicted))
  if(!is.null(weather)) {
    if(anyDuplicated(weather$Year))stop("Duplicate weather-driven annual source years.")
    w <- setNames(weather$VIC,weather$Year)
    raw_stats <- historical$ms_ratio_moments(anchor_get(w,late))
    rows[[length(rows)+1L]] <- score("PNWNAmet VIC","PNWNAmet","PNWNAmet","weather","",raw_stats$center,raw_stats$cov)
  }
  ids <- sort(unique(precip$Series[precip$Series!="Observed"]))
  qids <- unique(flow$Series[flow$Series!="Observed"])
  if(!setequal(ids,qids))stop("Precipitation and flow model identifiers differ.")
  for(j in seq_along(ids)) {
    id <- ids[j];key <- unique(precip[precip$Series==id,c("Model","Scenario","Realization")])
    qkey <- unique(flow[flow$Series==id,c("Model","Scenario","Realization")])
    if(nrow(key)!=1L || nrow(qkey)!=1L ||
       !identical(as.character(unlist(key)),as.character(unlist(qkey))))
      stop("Mismatched climate and flow identity for ",id)
    v <- value(precip,id,common)
    coeval <- as.character(key$Model)%in%c("PNWNAmet","Creston","Arrow Creek")
    source_ix <- if(coeval)ix else anchor_draw_ledgers(list(early=early,late=late),B,fit$settings$seed+10000L+j)
    m <- transfer(v,source_ix)
    if(id%in%flow$Series) {
      vq <- value(flow,id,late)
      # Raw-flow panels retain the same exact empirical-bootstrap/delta
      # covariance as their identical historical raw-flow counterparts.
      raw_stats <- historical$ms_ratio_moments(anchor_get(vq,late))
      rows[[length(rows)+1L]] <- score("Raw VIC flow",id,key$Model,key$Scenario,key$Realization,raw_stats$center,raw_stats$cov)
    }
    rows[[length(rows)+1L]] <- score("GCM precipitation transfer",id,key$Model,key$Scenario,key$Realization,m[1,],anchor_cov(m),draws=m)
  }
  coefficients <- data.frame(Ratio=c("LCV","Lskew","Lkurt"),
    EarlyGoat=fit$point$q_train,EarlyPrecip=fit$point$p_train,Multiplier=fit$beta,
    EarlyN=fit$ntrain,EarlyFirst=min(fit$train_years),EarlyLast=max(fit$train_years),
    SelectedBootstrap=fit$point$selected_index,SelectionDistance=fit$point$distance)
  list(scores=do.call(rbind,rows),coefficients=coefficients,sensitivity=fit$point$candidates)
}
historical$cross_transfer <- goat_tau_cross_transfer

# The nested historical environments resolve these helpers explicitly when
# this standalone file is sourced into its CLI's private environment.
for(.goat_env in list(goat,historical,measured,model,focused_observed)) {
  .goat_env$goat_window_size <- goat_window_size
  .goat_env$goat_window_label <- goat_window_label
  .goat_env$goat_tau_beta <- goat_tau_beta
  .goat_env$goat_tau_state <- goat_tau_state
}
rm(.goat_env)

goat_tau_restore <- function(results_dir) {
  root <- file.path(results_dir,"Tables","Historical_validation")
  file <- file.path(root,"Observed","Regularized_tau_bootstrap.rds")
  if(!file.exists(file))stop("This statistical revision requires a new full run. Replotting an older run cannot calculate the regularized coefficients or the calibration-sized GoF windows. Run Rscript analysis.R first.")
  main <- readRDS(file)
  if(!identical(main$settings$ratio_covariance_policy,GOAT_RATIO_COVARIANCE_POLICY))
    stop("Saved results use different admissibility bounds. Run the full current analysis before replotting.")
  if(!isTRUE(main$settings$B==GOAT_RESAMPLES) || !isTRUE(main$settings$candidates==GOAT_RESAMPLES))
    stop("Saved calibration does not use 2000 outer and inner resamples. Run the full current analysis before replotting.")
  if(is.null(main$point$beta) || is.null(main$year_draws) || main$settings$lambda!=1)
    stop("The saved regularized calibration is incomplete.")
  fits <- list(`5`=main)
  for(day in c(1L,7L)) {
    f <- file.path(root,"Duration_tau_transfer",paste0(day,"_day"),"Regularized_tau_bootstrap.rds")
    if(!file.exists(f))stop("Missing saved duration calibration: ",f)
    fits[[as.character(day)]] <- readRDS(f)
    if(!identical(fits[[as.character(day)]]$settings$ratio_covariance_policy,GOAT_RATIO_COVARIANCE_POLICY))
      stop("Saved duration calibration uses different admissibility bounds: ",day,"-day. Run the full current analysis.")
    if(!isTRUE(fits[[as.character(day)]]$settings$B==GOAT_RESAMPLES) ||
       !isTRUE(fits[[as.character(day)]]$settings$candidates==GOAT_RESAMPLES))
      stop("Saved duration calibration does not use 2000 resamples: ",day,"-day. Run the full current analysis.")
  }
  goat_tau_state$fits <- fits;goat_tau_state$fit <- main
  goat_tau_state$annual <- main$annual
  goat_tau_state$width <- as.integer(main$ntrain)
  goat_tau_state$settings <- main$settings
  goat_tau_state$cache_settings <- main$settings[c("B","candidates","lambda","seed",
    "ratio_covariance_policy")]
  invisible(main)
}

goat_admissible_covariance_self_test <- function() {
  # The first row is the point estimate, never a bootstrap draw. Four valid
  # replicates, one invalid L-CV, one invalid L-kurtosis, and one failed draw.
  x <- rbind(c(.2,.1,.15), c(.19,.08,.12), c(.21,.11,.16),
    c(.22,.09,.14), c(.18,.12,.18), c(1.2,.1,.15),
    c(.2,.6,-.1), c(NA,.1,.15))
  ok <- focus_flow_ratio_valid(x)
  stopifnot(identical(ok,c(rep(TRUE,5L),rep(FALSE,3L))))
  boundary <- rbind(c(.6,.1,.15),c(.6,.2,.15),c(.6,.2-5e-13,.15),
    c(.6,.2-1e-8,.15),c(.8,0,.2))
  stopifnot(identical(focus_flow_ratio_valid(boundary),c(FALSE,TRUE,TRUE,FALSE,FALSE)),
    identical(focus_flow_ratio_valid(boundary),!nzchar(apply(boundary,1L,lm_ratio_issue))))
  expected <- stats::cov(x[2:5,,drop=FALSE])
  stopifnot(isTRUE(all.equal(anchor_cov(x),expected,tolerance=1e-12)),
    all(is.na(anchor_cov(x,c(TRUE,TRUE,TRUE,TRUE,FALSE,TRUE,TRUE,TRUE)))))
  # Coefficient/residual vectors need not themselves satisfy ratio bounds;
  # the mask comes from the corresponding transferred ratio triplet.
  beta <- 10*x[-1L,,drop=FALSE]
  stopifnot(isTRUE(all.equal(goat_tau_cov(beta,ok[-1L]),
    stats::cov(beta[1:4,,drop=FALSE]),tolerance=1e-12)))
  # Regional eligibility must exclude a draw even if invalid members cancel
  # in the regional average. Check the common mask and cross-block identity.
  y <- x; y[6L,1L] <- -.8; y[7L,] <- c(.2,-.6,.8)
  pooled <- (x+y)/2
  common <- focus_flow_ratio_valid(x) & focus_flow_ratio_valid(y) & focus_flow_ratio_valid(pooled)
  reg <- anchor_regional_covariance_audit(list(a=x,b=y),c(.5,.5),pooled,common,
    data.frame(Series="Synthetic",EndYear=2000L),5L)
  stopifnot(nrow(reg$checks)==1L,reg$checks$Draws==4L,
    isTRUE(reg$checks$CovarianceIdentityPass),nrow(reg$blocks)==3L,
    isTRUE(all.equal(anchor_cov(pooled,common),expected,tolerance=1e-12)))
  message("Admissible bootstrap covariance self-test passed.")
  invisible(TRUE)
}

goat_tau_self_test <- function() {
  goat_admissible_covariance_self_test()
  previous <- as.list(goat_tau_state,all.names=TRUE)
  on.exit({rm(list=ls(goat_tau_state,all.names=TRUE),envir=goat_tau_state)
    list2env(previous,envir=goat_tau_state)},add=TRUE)
  required <- c("lmomco","MASS")
  if(any(!vapply(required,requireNamespace,logical(1),quietly=TRUE)))
    stop("Install lmomco before running the numerical self-test.")
  years <- 1914:1985
  p <- 80+15*sin(seq_along(years)*.63)+8*cos(seq_along(years)*1.17)+seq_along(years)*.25
  q <- 3+.015*p+1.4*sin(seq_along(years)*.39)^2+seq_along(years)*.005
  a <- data.frame(Year=years,Goat=q,P_08_09=p)
  # Small synthetic fixture only: not a manuscript analysis or uncertainty estimate.
  f <- goat_tau_evaluate(a,B=99L,candidates=199L,seed=98123L,progress=FALSE)
  goat_tau_state$fits <- list(`5`=f,`1`=f,`7`=f)
  goat_tau_state$width <- f$ntrain
  candidate <- f$point$candidates
  best <- candidate$Candidate[which.min(ifelse(candidate$Admissible,
    candidate$MahalanobisSquared,Inf))]
  stopifnot(f$point$selected_index==best,
    identical(as.numeric(f$beta),as.numeric(candidate[best,c("Beta2","Beta3","Beta4")])),
    abs(f$point$distance-sqrt(stats::mahalanobis(f$point$prediction,
      f$point$q_late,f$point$metric_cov)))<1e-10,
    goat_window_size()==36L,
    all(is.finite(f$covariance$prediction)),
    isTRUE(all.equal(f$covariance$prediction,
      stats::cov(f$prediction_draws[f$diagnostics$AdmissiblePrediction,,drop=FALSE]),
      tolerance=1e-10)))
  beta0 <- goat_tau_regularized_beta(matrix(c(.2,.3,.4),1),
    matrix(c(.2,0,1e-14),1),c(.01,.01,.01))
  stopifnot(beta0[1,2]==0,abs(beta0[1,3])<1e-10)
  y <- list(anchor=f$test_years,reference=f$test_years,subset=tail(f$test_years,15L))
  ix <- goat_tau_projection_draw_ledgers(y,99L,718L)
  stopifnot(identical(ix$anchor,ix$reference),
    identical(ix$anchor,f$year_draws$late))
  v <- setNames(q,years)
  anchor <- goat_tau_projection_moments(goat_tau_projection_matrix(v,ix$anchor))
  stopifnot(max(abs(anchor$tau[-1L,]-f$observed_draws))<1e-12,
    identical(as.integer(ix$subset[1L,!is.na(ix$subset[1L,])]),tail(f$test_years,15L)))
  sample <- matrix(q[seq_len(36L)],nrow=1L)
  wanted <- as.numeric(lmomco::lmoms(as.numeric(sample),nmom=4L)$ratios[2:4])
  stopifnot(max(abs(goat_tau_lmom(sample)$tau[1,]-wanted))<1e-12)
  vt_samples <- rbind(p[seq_len(36L)],p[f$train_position_draws[1L,]])
  vt <- goat_test_tau_variance(vt_samples)
  for(i in seq_len(nrow(vt_samples)))
    stopifnot(max(abs(vt$variance[i,]-diag(goat_tau_stats(vt_samples[i,])$cov)))<1e-10)
  ti <- f$train_indices; li <- f$test_indices
  ix <- list(train=f$train_position_draws,test=f$test_position_draws)
  bank1 <- goat_test_bank(q[ti],q[li],f$settings$B,f$settings$seed,ix)
  bank2 <- goat_test_bank(q[ti],rev(q[li])+.2,f$settings$B,f$settings$seed,ix)
  t1 <- goat_test_transfer(p[ti],p[li],bank1$q0,bank1$train,bank1$test,f$settings$lambda)
  t2 <- goat_test_transfer(p[ti],p[li],bank2$q0,bank2$train,bank2$test,f$settings$lambda)
  stopifnot(identical(t1$beta,t2$beta),identical(t1$predicted,t2$predicted),
    max(abs(t1$beta[1L,]-f$point$central_beta))<1e-10)
  keep <- which(t1$admissible[-1L])+1L
  stopifnot(length(keep)>=4L,isTRUE(all.equal(t1$covariance,
    stats::cov(t1$predicted[keep,,drop=FALSE]),tolerance=1e-10)))
  message("Independent regularized test self-check passed: exact penalty variance, shared bootstrap years, and no later-discharge leakage.")
  message("Regularized tau self-test passed: joint minimum-distance selection, direct bootstrap covariance, near-zero stability, shared observed draws, and 36-season window size.")
  invisible(TRUE)
}


# Training-only regularized transfer: no later discharge enters the coefficient
# estimator. The predictor catalog supplies precipitation or Kelvin temperatures.
# Compute the exact Wang--Hutson L-moment covariance diagonal after the ratio
# Jacobian for EVERY training resample, in batches using its cached rank kernel.
# ============================================================================
# Independent training-only transfer and uncertainty
# ============================================================================
goat_test_tau_variance <- function(samples) {
  samples <- as.matrix(samples)
  n <- ncol(samples)
  stopifnot(n>=4L,all(is.finite(samples)))
  x <- t(vapply(seq_len(nrow(samples)),function(i)
    sort.int(samples[i,],method="quick"),numeric(n)))
  k <- historical$goat_lmr_count_kernel(n)
  L <- x %*% k$weights
  tau <- cbind(L[,2]/L[,1],L[,3]/L[,2],L[,4]/L[,2])
  delta <- x[,-1L,drop=FALSE]-x[,-n,drop=FALSE]
  ii <- lapply(1:4,function(i)seq.int(i,4L*(n-1L),by=4L))
  cross <- function(i,j)rowSums((delta %*% k$cov[ii[[i]],ii[[j]],drop=FALSE])*delta)
  c11 <- cross(1,1); c12 <- cross(1,2); c22 <- cross(2,2)
  c23 <- cross(2,3); c33 <- cross(3,3); c24 <- cross(2,4); c44 <- cross(4,4)
  # Variances of L2/L1, L3/L2 and L4/L2. Algebraically diag(J C J').
  variance <- cbind((tau[,1]^2*c11-2*tau[,1]*c12+c22)/L[,1]^2,
    (tau[,2]^2*c22-2*tau[,2]*c23+c33)/L[,2]^2,
    (tau[,3]^2*c22-2*tau[,3]*c24+c44)/L[,2]^2)
  tau[!is.finite(tau)] <- NA_real_
  variance[!is.finite(variance)|variance<0] <- NA_real_
  colnames(tau) <- colnames(variance) <- goat_tau_ratio_names
  list(tau=tau,variance=variance)
}

goat_test_bank <- function(q_train,q_late,B=GOAT_RESAMPLES,seed=20261211L,indices=NULL) {
  q_train <- as.numeric(q_train);q_late <- as.numeric(q_late)
  stopifnot(length(q_train)>=4L,length(q_late)>=4L,B>=4L,
    all(is.finite(c(q_train,q_late))))
  if(is.null(indices))indices <- list(train=goat_tau_indices(length(q_train),B,seed+101L),
    test=goat_tau_indices(length(q_late),B,seed+211L))
  ti <- as.matrix(indices$train);li <- as.matrix(indices$test)
  check <- function(x,n)identical(dim(x),c(as.integer(B),as.integer(n))) &&
    !anyNA(x) && all(x==as.integer(x)) && all(x>=1L & x<=n)
  stopifnot(check(ti,length(q_train)),check(li,length(q_late)))
  q0 <- goat_tau_lmom(rbind(q_train,matrix(q_train[ti],nrow=B)))$tau
  q1 <- goat_tau_lmom(rbind(q_late,matrix(q_late[li],nrow=B)))$tau
  list(B=as.integer(B),train=ti,test=li,q0=q0,q1=q1,
    observed_cov=goat_tau_stats(q_late)$cov,
    stationary_cov=anchor_cov(q0))
}

# Point row = observed samples. Every subsequent row resamples the paired
# training Q and P and resamples later P. q_late is NOT an argument.
goat_test_transfer <- function(p_train,p_late,q0,ti,li,lambda=1) {
  p_train <- as.numeric(p_train);p_late <- as.numeric(p_late)
  B <- nrow(ti)
  stopifnot(nrow(q0)==B+1L,nrow(li)==B,ncol(ti)==length(p_train),
    ncol(li)==length(p_late),is.finite(lambda),lambda>0)
  training <- goat_test_tau_variance(rbind(p_train,matrix(p_train[ti],nrow=B)))
  p0 <- training$tau
  p1 <- goat_tau_lmom(rbind(p_late,matrix(p_late[li],nrow=B)))$tau
  beta <- q0*p0/(p0^2+lambda*training$variance)
  beta[!is.finite(beta)] <- NA_real_
  predicted <- q0+beta*(p1-p0)
  predicted[!is.finite(predicted)] <- NA_real_
  finite <- rowSums(is.finite(predicted))==3L
  issue <- apply(predicted,1L,lm_ratio_issue)
  admissible <- finite & !nzchar(issue)
  list(beta=beta,predicted=predicted,p0=p0,p1=p1,variance=training$variance,
    finite=finite,admissible=admissible,issue=issue,
    covariance=anchor_cov(predicted,admissible),
    coefficient_covariance=goat_tau_cov(beta[-1L,,drop=FALSE],admissible[-1L]))
}

goat_test_geometry <- function(centre,S,bank,directions) {
  ref <- historical$ms_ratio_region(bank$q1[1L,],bank$observed_cov)
  if(is.null(ref))stop("Observed test covariance is not positive definite.")
  region <- historical$ms_ratio_region(centre,S)
  d <- if(all(is.finite(centre)))sqrt(stats::mahalanobis(centre,bank$q1[1L,],bank$observed_cov)) else NA_real_
  if(is.null(region))return(list(distance=d,jaccard=rep(NA_real_,2L),
    observed_volume=rep(NA_real_,2L),other_volume=rep(NA_real_,2L),
    intersection=rep(NA_real_,2L),union=rep(NA_real_,2L)))
  c(list(distance=d),historical$ms_hist_regional_overlap(ref,region,directions))
}

goat_test_cov_fields <- function(S,prefix="Cov") {
  setNames(as.list(c(S[1,1],S[1,2],S[1,3],S[2,2],S[2,3],S[3,3])),
    paste0(prefix,c("22","23","24","33","34","44")))
}

# Extract selected predictor estimates directly from the shared screen bank.
# No second fit or resampling is performed for Figure 02d(b).
goat_screen_comparison <- function(annual,train,test,bank,t,transfer_geometry,baseline,directions) {
  stopifnot(identical(c(train,test),seq_len(nrow(annual))),
    ncol(bank$train)==length(train),ncol(bank$test)==length(test))
  centres <- list(bank$q1[1L,],t$predicted[1L,],bank$q0[1L,])
  covs <- list(bank$observed_cov,t$covariance,bank$stationary_cov)
  ids <- c("GOAT_OBS","P_08_09","GOAT_STATIONARY")
  labels <- c("Observed Goat","Aug–Sep precipitation transfer","Stationary early Goat")
  types <- c("observed","climate","stationary")
  held <- do.call(rbind,lapply(1:3,function(i) {
    centre <- centres[[i]]; S <- covs[[i]]
    g <- if(i==2L)transfer_geometry else if(i==3L)baseline else goat_test_geometry(centre,S,bank,directions)
    b <- if(i==2L)t$beta[1L,] else rep(NA_real_,3L)
    data.frame(Stage="Common-record predictor evaluation",PredictorID=ids[i],Predictor=labels[i],Type=types[i],
      Variable=if(i==2L)"P"else NA_character_,NTrain=if(i==1L)NA_integer_ else length(train),
      NTarget=length(test),NEstimate=if(i==3L)length(train)else length(test),
      Rho2=b[1],Rho3=b[2],Rho4=b[3],Pred2=centre[1],Pred3=centre[2],Pred4=centre[3],
      Obs2=bank$q1[1,1],Obs3=bank$q1[1,2],Obs4=bank$q1[1,3],
      goat_test_cov_fields(S),PassBasicDischargeBounds=!nzchar(lm_ratio_issue(centre)),
      LMRatioIssue=lm_ratio_issue(centre),SourceLMRatioIssue=if(i==2L)lm_ratio_issue(t$p1[1,])else "",
      Distance=g$distance,Jaccard50=g$jaccard[1],Jaccard95=g$jaccard[2],
      TargetMeasure50=g$observed_volume[1],TargetMeasure95=g$observed_volume[2],
      EstimateMeasure50=g$other_volume[1],EstimateMeasure95=g$other_volume[2],
      Intersection50=g$intersection[1],Intersection95=g$intersection[2],Union50=g$union[1],Union95=g$union[2],
      CoefficientTestDischargeUsed=FALSE,BootstrapDraws=bank$B,
      FiniteBootstrapDraws=if(i==2L)sum(t$finite[-1L])else sum(rowSums(is.finite(if(i==1L)bank$q1[-1L,,drop=FALSE]else bank$q0[-1L,,drop=FALSE]))==3L),
      AdmissibleBootstrapDraws=if(i==2L)sum(t$admissible[-1L])else sum(!nzchar(apply(if(i==1L)bank$q1[-1L,,drop=FALSE]else bank$q0[-1L,,drop=FALSE],1L,lm_ratio_issue))),
      StartYear=min(annual$Year[test]),EndYear=max(annual$Year[test]),row.names=NULL)
  }))
  s <- held[3L,];held$GainVsStationaryJ50 <- held$Jaccard50-s$Jaccard50
  held$GainVsStationaryJ95 <- held$Jaccard95-s$Jaccard95
  held$GainVsStationaryDistance <- s$Distance-held$Distance
  splits <- data.frame(Year=annual$Year,Block=ifelse(seq_len(nrow(annual))%in%train,"Training","Test"))
  list(held=held,splits=splits)
}


if(interactive() && isTRUE(getOption("goat.manuscript.autorun",TRUE)))run_goat_focused_manuscript()
