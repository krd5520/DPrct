#'Generate a frequency data.frame for multivariate histogram of mixed variable types
#'
#' @param data a data.frame to generate (epsilon,delta) differentially private version of
#' @param continuous.vars list of strings for the names, vector of indexes, or vector
#'    of logical for columns of data with continuous variables
#' @param num.bin a numeric value or vector of numeric values for the number of bins
#'    for each continuous variable. If =NA use bin.param to determine the number of bins
#' @param bin.param a numeric value in (0,1) to determine number of bins for continuous
#'    variables to be used if num.bins==NA.
#' @param which.cont.out a logical if TRUE, return which.count and histogram data.frame.
#'    Default FALSE only returns histogram data.frame
#' @param return.time a logical to indicate if the computation times should be
#'    returned with the synthetic data. Default is \code{FALSE}.
#' @return if which.count.out=FALSE, returns a data frame with frequencies of each combination of categorical and discretized continuous variables. If which.cont.out=TRUE and there are continuous variables, returns a list with the first element is the mv histogram and the second is the which.cont variable.
#'
#' @importFrom dplyr bind_rows mutate_all
#' @importFrom parallel mclapply
#'@examples
#'multivariate_histogram(mtcars[,2:4],continuous.vars=c("disp","hp"),num.bin=3)
#'
#'@family syntheticData
#'@export
multivariate_histogram<-function(data,continuous.vars=NULL,
                                 num.bin=NULL,bin.param=NA,
                                 which.cont.out=FALSE,return.time=TRUE,check.cont=F){
  ### Check Inputs ###
  stopifnot(base::is.data.frame(data)) #check data input

  ### Multivariate Number of Bins Vector ####
  ## each entry is the number of bins for the corresponding column in data

  #get number of continuous variables
  if(base::is.null(continuous.vars)){ #if continuous.vars=NULL
    num.continuous=0 #number continuous variables=0, no need num.bin or bin.param
    #mx.n.combos=prod(sapply(colnames(data),function(x)length(table(data[,x],useNA = "ifany"))))
    #return(base::data.frame(base::table(data)))
    cat.data=data
  }else{ #if continuous.vars is supplied
    cont.data=data[,continuous.vars,drop=F] #subset data to be continuous variables
    if(base::ncol(cont.data)==0){
      warning(paste0("No continuous variables detected. Dimension of cont.data is...",dim(cont.data),"... and length of continuous.vars is...",length(continuous.vars)))

    }
    cat.data=data[,!(colnames(data)%in%colnames(cont.data)),drop=F]

    #number of continuous variables
    num.continuous=ncol(cont.data)
  }

  if(num.continuous>0){ #if there are continuous variables
    if(base::sum(base::sapply(cont.data,base::is.numeric))!=num.continuous){ #check columns are numeric
      stop(
        base::paste("Continuous variables selected are not numeric values. Columns Selected:",
                    base::paste(base::colnames(cont.data),collapse=", ")))
    } #end if continuous variables are not numeric

    #if there are continuous variables, either num.bin or bin.param must be numeric
    stopifnot(base::is.numeric(num.bin)|base::is.numeric(bin.param))
    if(base::is.numeric(num.bin)==T){ #num.bin must be a single value or a value for each column
      stopifnot(length(num.bin)==1|base::length(num.bin)==num.continuous)

      if(base::length(num.bin)==1){ #if num.bin is single value
        num.bin=base::rep(num.bin,num.continuous)
      } #end if num.bin single value

    }else{ #if num.bin not supplied bin.param must be a single value between 0 and 1
      stopifnot(bin.param>0&bin.param<1)
      num.bin=base::rep(base::ceiling((base::nrow(cont.data)^bin.param)),num.continuous)
    }
    if(check.cont==T){
    cont.gr.bin=sapply(seq(1,num.continuous),function(i)length(unique(cont.data[,i]))>num.bin[i])
    if(sum(!cont.gr.bin)>0){
      cont.data=cont.data[,cont.gr.bin,drop=F]
      num.continuous=ncol(cont.data)
    }
    }
    if(num.continuous>0){
    which.cont=base::colnames(data)%in%base::colnames(cont.data) #logical if continuous variable
    data[,which.cont]=base::sapply(base::seq(1,ncol(cont.data)),
                                   function(i)continuous_bins(cont.data[,i],num.bin[i]))
    }else{
      which.cont=rep(F,ncol(data))
    }
  }# end if there are continuous variables




  mv.histogram=dplyr::count(data,data[seq(1,nrow(data)),],name="Freq")

  #if which.cont.out=TRUE return mv.histogram and which.cont,else only mv.histogram
  if(which.cont.out==TRUE){
    if(ncol(cat.data)==0){
      if(length(num.bin)>1){
      num.possible=base::prod(num.bin)
      }else{
        num.possible=num.bin^num.continuous
      }
    }else{
      num.from.cat = base::prod(sapply(cat.data,function(x)base::length(levels(as.factor(x)))))
      if(length(num.bin)>1){
        num.possible=base::prod(num.bin)*num.from.cat
      }else{
        num.possible=(num.bin^num.continuous)*num.from.cat
      }
    }
    warning(paste0("in multivariate:", num.possible))
    return(base::list(mv.histogram,which.cont,num.possible))
  }else{
    return(mv.histogram)
  }
}

