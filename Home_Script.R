
############################# BIENVENUE #############################

############# I SOLEMNLY SWEAR THAT I AM UP TO NO GOOD ##############

## Loading packages

library(lavaan)
library(MASS)
library(metafor)

#############
## Functions

## Generating data with specified sample size (n),
## correlations between variables (rm), means (mv),
## standard deviations (sv), and names on variables (nv)

datafun <- function(n,rm,mv,sv,nv,ss=1234){
  
  cm <- diag(sv) %*% rm %*% diag(sv)
  set.seed(ss)
  df <- data.frame(mvrnorm(n=n,mu=mv,Sigma=cm,empirical=T))
  names(df) <- nv
  return(df)
}

## Taking two longitudinal data sets (with X and Y)
## and estimating the three effects (a1,b1,c1) with
## SE and CI, in both directions

PmcEffFun <- function(dfx,dfy){
  
  persmean.x <- rowMeans(dfx,na.rm=T) ## individual mean on X
  persmean.y <- rowMeans(dfy,na.rm=T) ## individual mean on Y
  
  pmc.x <- dfx - persmean.x ## centered X
  pmc.y <- dfy - persmean.y ## centered Y
  
  numvar <- ncol(pmc.x) ## number of variables
  
  diff.x <- pmc.x[,2:numvar] - pmc.x[,1:(numvar-1)] ## delta, X
  diff.y <- pmc.y[,2:numvar] - pmc.y[,1:(numvar-1)] ## delta, Y
  
  numrun <- ncol(diff.x) ## number of time frames
  
  bx <- sex <- lowx <- uppx <- by <- ## empty vectors, filled below
    sey <- lowy <- uppy <- vector()
  
  for(i in 1:numrun){ ## for each time frame
    
    ## equations 1, 2, and 3 for X -> Y
    
    fit1.x <- lm(diff.y[,i] ~ pmc.x[,i] + pmc.y[,i])
    fit2.x <- lm(diff.y[,i] ~ pmc.x[,i] + pmc.y[,(i+1)])
    fit3.x <- lm(diff.y[,i] ~ pmc.x[,i])
    
    ## equations 1, 2, and 3 for Y -> X
    
    fit1.y <- lm(diff.x[,i] ~ pmc.y[,i] + pmc.x[,i])
    fit2.y <- lm(diff.x[,i] ~ pmc.y[,i] + pmc.x[,(i+1)])
    fit3.y <- lm(diff.x[,i] ~ pmc.y[,i])
    
    ## a1, b1, and c1 for X -> Y
    
    b1.x <- fit1.x$coefficients[2]
    b2.x <- fit2.x$coefficients[2]
    b3.x <- fit3.x$coefficients[2]
    
    ## a1, b1, and c1 for Y -> X
    
    b1.y <- fit1.y$coefficients[2]
    b2.y <- fit2.y$coefficients[2]
    b3.y <- fit3.y$coefficients[2]
    
    ## SE for effects
    
    se1.x <- summary(fit1.x)$coefficients[2,2]
    se2.x <- summary(fit2.x)$coefficients[2,2]
    se3.x <- summary(fit3.x)$coefficients[2,2]
    
    se1.y <- summary(fit1.y)$coefficients[2,2]
    se2.y <- summary(fit2.y)$coefficients[2,2]
    se3.y <- summary(fit3.y)$coefficients[2,2]
    
    ## CI for effects
    
    low1.x <- confint(fit1.x)[2,1]
    low2.x <- confint(fit2.x)[2,1]
    low3.x <- confint(fit3.x)[2,1]
    
    low1.y <- confint(fit1.y)[2,1]
    low2.y <- confint(fit2.y)[2,1]
    low3.y <- confint(fit3.y)[2,1]
    
    upp1.x <- confint(fit1.x)[2,2]
    upp2.x <- confint(fit2.x)[2,2]
    upp3.x <- confint(fit3.x)[2,2]
    
    upp1.y <- confint(fit1.y)[2,2]
    upp2.y <- confint(fit2.y)[2,2]
    upp3.y <- confint(fit3.y)[2,2]
    
    ## Combining to vectors
    
    bv.x <- c(b1.x,b2.x,b3.x)
    bv.y <- c(b1.y,b2.y,b3.y)
    
    sev.x <- c(se1.x,se2.x,se3.x)
    sev.y <- c(se1.y,se2.y,se3.y)
    
    lowv.x <- c(low1.x,low2.x,low3.x)
    lowv.y <- c(low1.y,low2.y,low3.y)
    
    uppv.x <- c(upp1.x,upp2.x,upp3.x)
    uppv.y <- c(upp1.y,upp2.y,upp3.y)
    
    ## Adding to total vectors
    
    bx <- c(bx,bv.x)
    by <- c(by,bv.y)
    
    sex <- c(sex,sev.x)
    sey <- c(sey,sev.y)
    
    lowx <- c(lowx,lowv.x)
    lowy <- c(lowy,lowv.y)
    
    uppx <- c(uppx,uppv.x)
    uppy <- c(uppy,uppv.y)
  }
  
  ## Vectors to data frame
  
  dfres <- data.frame(bx=bx,sex=sex,lowx=lowx,uppx=uppx,
                      by=by,sey=sey,lowy=lowy,uppy=uppy)
  
  return(dfres) ## functions returns the data frame
}


#############
## Generating data

## Correlations reported by Xiao et al.

lower <- "

1
.606 1 
.512 .602 1 
.549 .407 .363 1
.469 .532 .412 .637 1
.377 .379 .435 .550 .668 1
.469 .369 .313 .586 .434 .379 1
.415 .475 .369 .420 .623 .456 .531 1
.302 .346 .391 .320 .433 .588 .442 .551 1

"

rm <- lav_getcov(lower, lower=T, diagonal = T) ## from half to full matrix

mv <- c(2.92,3.04,3.12,2.93,3.32,3.62,2.85,3.16,3.41) ## means
sv <- c(0.44,0.43,0.42,0.52,0.44,0.36,0.61,0.59,0.52) ## sd
n <- 1962 ## sample size
nv <- c("x1","x2","x3","y1","y2","y3","z1","z2","z3") ## naming

dfsim <- datafun(n=n,rm=rm,mv=mv,sv=sv,nv=nv) ## generating the data

df.hle <- dfsim[,1:3] ## HLE
df.ld <- dfsim[,4:6] ## LD
df.ef <- dfsim[,7:9] ## EF

#############
## Figure

panlab <- c("A: HLE → EF", "B: EF → HLE", 
            "C: HLE → LD", "D: LD → HLE",
            "E: EF → LD", "F: LD → EF") ## labels on top

slab <- c("7.RMA","", ## labels for y-axis
          "6.c1.2","5.b1.2","4.a1.2",
          "3.c1.1","2.b1.1","1.a1.1")

cx <- 0.8 ## sizing factor

r.low <- -0.95 ## range, lower
r.upp <- 0.2 ## range, upper

f.upp <- r.upp+0.7*(r.upp-r.low) ## room for text

if(dev.cur()==2) dev.off() ## removing earlier plots
par(mar=c(0,1,1.4,0), oma=c(2.2,3,0,1.4), mfrow=c(3,2)) ## setting margins and layout

pl <- 1 ## keeping track of panels

for(k in 1:3){ ## for three combinations
  
  if(k==1) restab <- PmcEffFun(dfx=df.hle,dfy=df.ef) ## HLE and EF
  if(k==2) restab <- PmcEffFun(dfx=df.hle,dfy=df.ld) ## HLE and LD
  if(k==3) restab <- PmcEffFun(dfx=df.ef,dfy=df.ld) ## EF and LD
  
  ## Meta-analysis, following Bartos et al.
  
  we <- 1/nrow(restab) ## weighting the effects equally
  
  ran.x <- rma(yi=restab$bx, vi=restab$sex^2)
  res.x <- rma(yi=restab$bx, vi=(restab$sex^2)/we, tau=ran.x$tau2)
  
  ran.y <- rma(yi=restab$by, vi=restab$sey^2)
  res.y <- rma(yi=restab$by, vi=(restab$sey^2)/we, tau=ran.y$tau2)
  
  ## Meta-analytic effects, with CI
  
  metb.x <- as.numeric(res.x$b); metlow.x <- res.x$ci.lb; metupp.x <- res.x$ci.ub
  metb.y <- as.numeric(res.y$b); metlow.y <- res.y$ci.lb; metupp.y <- res.y$ci.ub
  
  ## Plotting
  
  for(i in 1:2){ ## in both directions
    
    if(i==1){ ## X → Y
      
      bv <- restab$bx
      lowv <- restab$lowx
      uppv <- restab$uppx
      metb <- metb.x
      metlow <- metlow.x
      metupp <- metupp.x
    }
    
    if(i==2){ ## Y → X
      
      bv <- restab$by
      lowv <- restab$lowy
      uppv <- restab$uppy
      metb <- metb.y
      metlow <- metlow.y
      metupp <- metupp.y
      
    }
    
    numeff <- nrow(restab)+2 ## number of rows per panel (one is empty)
    
    plot(c(r.low,f.upp),c(0.5,(numeff+0.5)), type="n",xaxt="n",yaxt="n",xlab="",ylab="") ## empty plot
    if(k==3) axis(1,at=0,labels=0, cex.axis=cx) ## x-tics
    axis(2,at=1:numeff,labels=F, las=1, cex.axis=cx) ## y-tics
    if(i==1) axis(2,at=1:numeff,labels=slab, las=1, cex.axis=cx) ## y-labels
    
    mtext(panlab[pl],3, line=0.2, cex=cx) ## label on top
    
    lines(c(0,0),c(-1,100),col="gray") ## vertical gray line at x=0
    
    yval <- numeff ## y-placement
    
    for(j in 1:nrow(restab)){ ## for each effect
      
      tx <- paste(round(bv[j],2)," [", round(lowv[j],2),"; ", 
                  round(uppv[j],2),"]", sep="") ## string with values
      
      lines(c(-2,r.upp),c(yval,yval), col="gray") ## vertical gray line
      arrows(lowv[j],yval,uppv[j],yval,angle=90,code=3,length=0.05,lwd=2) ## CI
      points(bv[j],yval,pch=21,col="black",bg="black") ## point for effect
      text(r.upp,yval,tx,pos=4,cex=cx) ## adding string with values
      
      yval <- yval-1 ## next row, please
    }
    
    lines(c(-2,5),c(2,2),lty=2) ## dashed line
    lines(c(-2,r.upp),c(1,1),col="gray") ## gray vertical line
    
    polygon(c(metlow,metb,metupp,metb), c(1,1.5,1,0.5), ## diamond for RMA 
            col = "black", border = "black", lwd = 1)
    
    tx.ma <- paste(round(metb,2)," [", round(metlow,2),"; ", round(metupp,2),"]", sep="") ## string with values
    text(r.upp,1,tx.ma,pos=4,cex=cx) ## adding string of values
    
    pl <- pl+1
  }
}

########################## MISCHIEF MANAGED #########################

############################# AU REVOIR #############################

