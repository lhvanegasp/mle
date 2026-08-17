library(gamlss)
library(numDeriv)
library(gsl)

MLE <- function(y, transf=c("sinh","asinh","Tukey"), plot.it=TRUE,
                dist=c("Gaussian","Student-t","Laplace","Logistic"),
                epsilon=0.0001, maxiter=2000, start=NULL){
	if(is.null(start)) start <- c(mean(y),sd(y),0,1) 			
	transf <- match.arg(transf)
	dit <- match.arg(dist)
	if(transf=="sinh"){
	  h <- function(x) sinh(x)
	  ih <- function(x) asinh(x)
	  dh <- function(x) cosh(x)  
	}
	if(transf=="asinh"){
	  h <- function(x) asinh(x)
	  ih <- function(x) sinh(x)
	  dh <- function(x) 1/cosh(asinh(x))  
	}
	if(transf=="Tukey"){
	  h <- function(x) x*exp(x^2)
	  ih <- function(x) sign(x)*sqrt(lambert_W0(2*x^2)/2)
	  dh <- function(x) exp(x^2)*(1 + 2*x^2)
	}
	if(dist=="Student-t"){
	  g_nu <- function(x,nu) dt(sqrt(x),df=nu)
	  FZ <- function(x,nu) cbind(pt(x,df=nu,log.p=TRUE),pt(x,df=nu,lower.tail=FALSE,log.p=TRUE))
	}  
	if(dist=="Laplace"){
 	  g_nu <- function(x,nu) exp(-sqrt(x)/2)/4
	  FZ <- function(x,nu) cbind(pPE(x,nu=1,sigma=2*sqrt(2),log.p=TRUE),pPE(x,nu=1,sigma=2*sqrt(2),lower.tail=FALSE,log.p=TRUE))
	}  
	if(dist=="Gaussian"){
	  g_nu <- function(x,nu) dnorm(sqrt(x))
	  FZ <- function(x,nu) cbind(pnorm(x,log.p=TRUE),pnorm(x,lower.tail=FALSE,log.p=TRUE))
	}
	if(dist=="Logistic"){
	  g_nu <- function(x,nu) dLO(sqrt(x))
	  FZ <- function(x,nu) cbind(pLO(x,log.p=TRUE),pLO(x,lower.tail=FALSE,log.p=TRUE))
	}
	mu_new <- start[1]
	sigma_new <- start[2]
	lambda_new <- start[3]
	tau_new <- start[4]
	nu_new <- 100
	iter <- tol <- 1
	objetivo <- function(x){
	             ytilde <- ih((y-x[1])/exp(x[2]))
	             z <- (ytilde-lambda_old)/tau_old
	            -sum(log(g_nu(z^2,nu_old)) - log(dh(ytilde)*exp(x[2])*tau_old))
	}
	while(tol > epsilon & iter <= maxiter){
 		 mu_old <- mu_new
		 sigma_old <- sigma_new
		 lambda_old <- lambda_new
		 tau_old <- tau_new
		 nu_old <- nu_new
		 out <- optim(c(mu_old,log(sigma_old)),fn=objetivo,gr=function(x)grad(objetivo,x),method="BFGS")
		 mu_new <- out$par[1]
		 sigma_new <- exp(out$par[2])
		 x <- ih((y - mu_new)/sigma_new)
		 if(dist=="Student-t"){
		    out <- gamlss(x~1, family=TF, control=gamlss.control(trace=FALSE))
			if(out$converged){
			   lambda_new <- coef(out,what="mu")
		       tau_new <- exp(coef(out,what="sigma"))
		       nu_new <- exp(coef(out,what="nu"))
			}else message("The optimization algorithm failed to converge!!\n")  
		 }
		 if(dist=="Logistic"){
		    out <- gamlss(x~1, family=LO, control=gamlss.control(trace=FALSE))
			if(out$converged){
			  lambda_new <- coef(out,what="mu")
		      tau_new <- exp(coef(out,what="sigma"))
			  nu_new <- nu_old
			}else message("The optimization algorithm failed to converge!!\n")    
		 }
		 if(dist=="Gaussian"){
			lambda_new <- mean(x)
			tau_new <- sqrt(mean((x - lambda_new)^2))
			nu_new <- nu_old
		 }
	     if(dist=="Laplace"){
		    lambda_new <- median(x)
			tau_new <- mean(abs(x-lambda_new)/2)
			nu_new <- nu_old
		 }
		 tol <- max(c(abs((mu_old-mu_new)/mu_old),abs(sigma_old-sigma_new)/sigma_old,
			          abs((lambda_old-lambda_new)/lambda_old),abs(tau_old-tau_new)/tau_old),
					  abs(nu_old-nu_new)/nu_old)
		 iter <- iter + 1
	}
	out_ <- list(coef=c(mu_new,sigma_new,lambda_new,tau_new,nu_new),dist=dist,transf=transf)
	names(out_$coef) <- c("mu","sigma","lambda","tau","nu")	
	out_$tol <- tol
	if(plot.it){
	   ff <- function(x){
		      ytilde <- ih((x-out_$coef[1])/out_$coef[2])
		      ff <- g_nu(((ytilde-out_$coef[3])/out_$coef[4])^2,out_$coef[5])/(out_$coef[2]*out_$coef[4]*dh(ytilde))
			  ff
		}	  
		dev.new()
		x <- y
	    hist(x, freq=FALSE, breaks=20, main=paste0("h(t)=",transf," and ",dist," baseline distribution"))
	    curve(ff(x), col="blue", add=TRUE)
	    x0 <- seq(min(x),max(x),length=1000)
	    out_$ff <- cbind(x0,ff(x0))
	}
	ytilde <- ih((y - out_$coef[1])/out_$coef[2])
	z <- (ytilde - out_$coef[3])/out_$coef[4]
	ff <- function(x){
	      ytilde <- ih((y-x[1])/x[2])
		 -sum(log(g_nu(((ytilde-x[3])/x[4])^2,x[5])/(x[2]*x[4]*dh(ytilde))))
	}
	if(dist=="Student-t"){
	   hessiana <- hessian(ff,out_$coef)
	   chols <- try(chol(hessiana),silent=TRUE)
	   out_$se <- sqrt(diag(chol2inv(chols)))
	}else{
	   hessiana <- hessian(ff,out_$coef[1:4])
	   chols <- try(chol(hessiana),silent=TRUE)
	   out_$se <- c(sqrt(diag(chol2inv(chols))),NA)
	   out_$coef[5] <- NA
	}
	names(out_$se) <- names(out_$coef)
	out_$AIC <- 2*ff(out_$coef) + 2*ifelse(dist=="Student-t",5,4)
	out_$BIC <- 2*ff(out_$coef) + log(length(y))*ifelse(dist=="Student-t",5,4)
	u <- FZ(z,out_$coef[5])
    u <- u[order(u[,1]),]
	i <- seq(1,length(z),1)
	out_$ad <- - length(z) - mean((2*i-1)*u[,1] + (2*length(z) + 1 - 2*i)*u[,2])
    out_$cvm <- 1/(12*length(z)) + sum((exp(u[,1])-(2*i-1)/(2*length(z)))^2)
	return(out_)
}
summarize <- function(x,digits){
			  x <- round(x,digits)
			  y <- vector()
			  for(i in 1:5) y <- c(y,paste0(x[i],"(",x[i+5],")"))
			  return(c(y,x[11:13]))
}	
