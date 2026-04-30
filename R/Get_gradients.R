# Function to loop SS runs and calculate parameter gradient changes when each 
# data point is replaced with expected values.

#' Function to loop SS runs and calculate parameter gradient changes when each 
#' data point is replaced with expected values.
#'
#' @param dir The director for completed stock synthesis assessment
#' @param data_point A specific data point to calculate gradients for 
#'                  (Default: Calculate for all data points when = NULL)
#'
#' @author Nathan R. Vaughan
#'
#' @return A list object with parameter gradient components for each data point
#'


Get_parameter_gradients <- function(dir, 
                                    data_point = NULL, 
                                    Verbose = FALSE, 
                                    SS_exe = NULL,
                                    Run_in_MSE = FALSE){
  
  dir <- "C:/Users/Nathan/Documents/NOAA/temp"
  Verbose <- FALSE
  Run_in_MSE <- FALSE
  SS_exe <- NULL
  options(max.print = 1000000)
  setwd(normalizePath(paste0(dir)))
  
  os <- .Platform[["OS.type"]]
  if(Run_in_MSE == TRUE){
    bin <- SSMSE:::get_bin("ss")
  }else{
    if(!is.null(SS_exe)){
      
    }else if(file.exists("ss")){
      SS_exe <- "ss"
    }else if(file.exists("ss.exe")){
      SS_exe <- "ss"
    } else if(file.exists("ss3.exe")){
      SS_exe <- "ss3"
    } else if(file.exists("SS_opt.exe")){
      SS_exe <- "SS_opt"
    } else if(file.exists("ss3_opt.exe")){
      SS_exe <- "ss3_opt"
    } else if(file.exists("ss3_win.exe")){
      SS_exe <- "ss3_win"
    }else{
      stop("Error: Couldn't find an expected SS executable name")
    }
  }
  if(file.exists("ss.par")){
    par_name <- "ss.par"
  }else if(file.exists("ss3.par")){
    par_name <- "ss3.par"
  }else{
    stop("Error: No par file found with name ss.par or ss3.par")
  }
  admb_options <- "-nohess"
  #Start by reading in base assessment files and results
  start <- r4ss::SS_readstarter(file.path(dir, "starter.ss"),
                          verbose = Verbose)
  dat <- r4ss::SS_readdat(
    file = file.path(dir, start[["datfile"]]),
    verbose = Verbose, section = 1
  )
  
  ctl <- r4ss::SS_readctl(file.path(dir, start[["ctlfile"]]),
                          verbose = Verbose,
                          use_datlist = TRUE, datlist = dat
  )
  
  ctl_final <- r4ss::SS_readctl(file.path(dir, "control.ss_new"),
                                verbose = Verbose,
                                use_datlist = TRUE, datlist = dat
  )
  
  
  outlist <- r4ss::SS_output(dir,
                             verbose = Verbose, printstats = FALSE,
                             covar = FALSE
  )
  
  
  
  #Extract the base assessment parameter gradient results
  
  parameter_gradients <- outlist$parameters[,"Gradient",drop=FALSE]
  colnames(parameter_gradients)[1] <- "base"
  #Modify control file to fix the bounds of estimated parameters very close to
  #their optimal estimates.
  
  #Does not turn on estimation of fixed parameters yet.
  
  #Need to figure out code to ignore non-numeric inputs such as 999 defaults and to 
  #work around parameters that SS rescales if bounds do not span 0 which happened
  #with selectivity/retention parameters. 
  
  #Buffer is the proportional range around the final value to set bounds
  #SS crashed if buffer was zero and also rounds values so if it is too close to 
  #zero it still crashes. Not sure how small is needed to have no effect on results
  #Should test this more once everything is running and working.
  param_buffer <- 0.0001 
  
  #List of all the parameter value objects in control file list that could have
  #estimated parameters so they can be bounded at final value.
  par_group_names <- c("MG_parms", "MG_parms_tv", 
                       "SR_parms", "SR_parms_tv",
                       "Q_parms", "Q_parms_tv", 
                       "size_selex_parms", "size_selex_parms_tv", 
                       "age_selex_parms", "age_selex_parms_tv", 
                       "dirichlet_parms")
  
  #Loop over each parameter value object and update initial, low, and high 
  #values to bound results. Skips over fixed values at the moment but 
  #hope to expand this to turn on bounded estimation to see how strong gradients
  #are on fixed parameters. 
  for(i in seq_along(par_group_names)){
    eval(parse(text=paste0(
      "if(!is.null(ctl$",par_group_names[i],")){
        ctl$",par_group_names[i],"$INIT <- ctl_final$",par_group_names[i],"$INIT
        ctl$",par_group_names[i],"$LO[ctl$",par_group_names[i],"$PHASE>0] <- ctl_final$",par_group_names[i],"$INIT[ctl$",par_group_names[i],"$PHASE>0]-param_buffer*abs(ctl_final$",par_group_names[i],"$INIT[ctl$",par_group_names[i],"$PHASE>0])
        ctl$",par_group_names[i],"$HI[ctl$",par_group_names[i],"$PHASE>0] <- ctl_final$",par_group_names[i],"$INIT[ctl$",par_group_names[i],"$PHASE>0]+param_buffer*abs(ctl_final$",par_group_names[i],"$INIT[ctl$",par_group_names[i],"$PHASE>0])
      }"
    )))
  }
  
  #Turn on reporting of expected values so that these can be used to replace
  #existing data points in gradient calculations
  start$N_bootstraps <- 2

  #Fix recruitment deviations as previous estimates and turn of estimation as
  #there is no way to bound these parameters so fixing them is the best we can
  #do at the moment.
  
  ctl$N_Read_recdevs <- length(outlist$recruit$Yr)
  ctl$recdev_input  <- data.frame("Year"=outlist$recruit$Yr,"recdev"=outlist$recruit$raw_dev)
  ctl$Fcast_recr_phase <- -1
  ctl$recdev_early_phase <- -1
  ctl$recdev_phase <- -1
  
  #Fix the estimated fishing mortality values
  
  F_parms_estim <- outlist$parameters[grep("F_fleet",row.names(outlist$parameters)),c(2,3),drop=FALSE] 
  
  extract_vals <- function(x){
    x1 <- strsplit(x=x[1],split=c("F_fleet_"),fixed=TRUE)[[1]][2]
    x2 <- strsplit(x=x1,split=c("_YR_"),fixed=TRUE)[[1]]
    x3 <- strsplit(x=x2[2],split=c("_s_"),fixed=TRUE)[[1]]
    results <- as.numeric(c(x2[1],x3))
    return(results)
  }
  
  temp_F_setup <- t(apply(F_parms_estim,MARGIN=1,FUN=extract_vals))
  temp_F_setup <- cbind(temp_F_setup,F_parms_estim[,c(2,2,2)]) 
  colnames(temp_F_setup) <- c("fleet", "yr", "seas", "Fvalue", "se", "phase")
  temp_F_setup[5] <- -999
  temp_F_setup[6] <- -1
  row.names(temp_F_setup) <- NULL
  ctl$F_setup2 <- temp_F_setup
  ctl$F_setup[3] <- length(ctl$F_setup2[,1])
  
  ctl$init_F$INIT <- ctl_final$init_F$INIT
  ctl$init_F$LO <- ctl$init_F$INIT - param_buffer*abs(ctl$init_F$INIT)
  ctl$init_F$HI <- ctl$init_F$INIT + param_buffer*abs(ctl$init_F$INIT)
  
  #Update starter and control files with changes  
  r4ss::SS_writestarter(mylist=start, overwrite = TRUE, verbose = Verbose)
  r4ss::SS_writectl(ctllist=ctl, outfile = file.path(dir, start[["ctlfile"]]), overwrite=TRUE, verbose = Verbose)
  
  #Run SS with new bounded/fixed parameters to get base gradients
  
  dir <- normalizePath(getwd())
  if(Run_in_MSE==FALSE){
    bin <- file.path(dir,SS_exe)
  }
  if (os == "unix") {
    system(
      paste0(
        "cd ", dir, ";", paste0(bin, " "),
        admb_options
      ),
      ignore.stdout = TRUE
    )
  } else {
    system(paste0(paste0(bin, " "), admb_options),
           invisible = TRUE, ignore.stdout = TRUE,
           show.output.on.console = FALSE
    )
  }
  Sys.sleep(0.05)
  
  #Read in the new results and extract the new parameter gradients
  
  outlist_bounded <- r4ss::SS_output(dir,
                             verbose = Verbose, printstats = FALSE,
                             covar = FALSE
  )
  
  
  parameter_gradient_reduced_bounds <- outlist_bounded$parameters[,"Gradient",drop=FALSE]
  
  colnames(parameter_gradient_reduced_bounds)[1] <- "bounded"
  
  parameter_gradients <- cbind(parameter_gradients,parameter_gradient_reduced_bounds)
  parameter_gradients_diff <- parameter_gradients
  parameter_gradients_diff[,1] <- parameter_gradients[,1]-parameter_gradients[,2]
  parameter_gradients_diff[,2] <- parameter_gradients[,2]-parameter_gradients[,2]
  
  gradient_data_adjust_details <- parameter_gradients[1:4,]
  row.names(gradient_data_adjust_details) <- c("year", "seas", "fleet", "data_type")
  gradient_data_adjust_details[,1]<-NA
  gradient_data_adjust_details[,2]<-NA
  #Get the new expected data frame to use as replacements for observed values
  dat_new_obs <- r4ss::SS_readdat(
    file = file.path(dir, "data.ss_new"),
    verbose = Verbose, section = 1
  )
  
  dat_new_exp <- r4ss::SS_readdat(
    file = file.path(dir, "data.ss_new"),
    verbose = Verbose, section = 2
  )
  #Setup loops to extract expected data values that will replace original observations
  #Start with common data sources. Could expand to add less common types as they
  #show up in assessments.
  data_to_loop <- c("catch", "CPUE", "discard_data", "lencomp", "agecomp")
  data_col_change <- c("'catch'", "'obs'", "'Discard'", "-c(1:6)", "-c(1:9)")
  
  dat <- dat_new_obs
  
  total_loops <- length(dat$catch[,1]) + 
    length(dat$CPUE[,1]) + 
    length(dat$discard_data[,1]) + 
    length(dat$lencomp[,1]) + 
    length(dat$agecomp[,1])
  
  curr_loop <- 0
  
  start_time <- Sys.time()
  min_loop_time <- 99999
  max_loop_time <- 0
  last_loop_end <- Sys.time()
  for(i in seq_along(data_to_loop)){
    print(paste0("Running data loop ",i," of ",length(data_to_loop)," to evalulate ",data_to_loop[i]," data."))
    temp_dat <- eval(parse(text=paste0("dat_new_obs$",data_to_loop[i])))
    if(!is.null(temp_dat)){
      for(j in seq_along(temp_dat[,1]))
      {
        print(paste0("Running data point ",j," of ",length(temp_dat[,1])))
        temp_dat_row <- temp_dat[j,,drop=FALSE]
        temp_dat_val <- eval(parse(text=paste0("temp_dat_row[,",data_col_change[i],",drop=FALSE]")))
        
        if(any(temp_dat_val!=0)){
          
          curr_loop <- curr_loop + 1
          
          eval(parse(text=paste0(
            "dat$",data_to_loop[i],"[",j,",",data_col_change[i],"] <- 
          dat_new_exp$",data_to_loop[i],"[",j,",",data_col_change[i],"]"
          )))
          
          r4ss::SS_writedat_3.30(datlist = dat, 
                                 outfile = file.path(dir, start[["datfile"]]), 
                                 verbose = Verbose, 
                                 overwrite = TRUE)
          
          #Run SS with modified data point
          #Run SS with new bounded/fixed parameters to get base gradients
          
          dir <- normalizePath(getwd())
          if(Run_in_MSE==FALSE){
            bin <- file.path(dir,SS_exe)
          }
          if (os == "unix") {
            system(
              paste0(
                "cd ", dir, ";", paste0(bin, " "),
                admb_options
              ),
              ignore.stdout = TRUE
            )
          } else {
            system(paste0(paste0(bin, " "), admb_options),
                   invisible = TRUE, ignore.stdout = TRUE,
                   show.output.on.console = FALSE
            )
          }
          Sys.sleep(0.05)
          
          outlist_mod <- r4ss::SS_output(dir,
                                             verbose = Verbose, printstats = FALSE,
                                             covar = FALSE
          )
          
          
          parameter_gradient_mod <- outlist_mod$parameters[,"Gradient",drop=FALSE]
          
          colnames(parameter_gradient_mod)[1] <- paste0("mod_",data_to_loop[i],"_",j)
          
          parameter_gradients <- cbind(parameter_gradients,parameter_gradient_mod)
          
          parameter_gradients_diff <-  cbind(parameter_gradients_diff,parameter_gradient_mod-parameter_gradients[,2])
          
          gradient_data_adjust_details <- cbind(gradient_data_adjust_details,parameter_gradient_mod[1:4,1,drop=FALSE])
          
          gradient_data_adjust_details[,length(gradient_data_adjust_details[1,])] <- unlist(c(temp_dat_row[1,1:3],i))
            
          eval(parse(text=paste0(
            "dat$",data_to_loop[i],"[",j,",",data_col_change[i],"] <- 
          dat_new_obs$",data_to_loop[i],"[",j,",",data_col_change[i],"]"
          )))
          
          r4ss::SS_writedat_3.30(datlist = dat, 
                                 outfile = file.path(dir, start[["datfile"]]), 
                                 verbose = Verbose, 
                                 overwrite = TRUE)
          this_loop_runtime <- difftime(Sys.time(),last_loop_end,units="secs")
          average_loop_runtime <- difftime(Sys.time(),start_time,units="secs")/  curr_loop  
          min_loop_time <- min(min_loop_time,this_loop_runtime)
          max_loop_time <- max(max_loop_time,this_loop_runtime)
          
          if(this_loop_runtime<60){
          print(paste0("Time to run data point ",j," was ",this_loop_runtime," seconds"))
          }else if(this_loop_runtime<3600){
            print(paste0("Time to run data point ",j," was ",this_loop_runtime/60," minutes"))
          }else if(this_loop_runtime<86400){
            print(paste0("Time to run data point ",j," was ",this_loop_runtime/3600," hours"))
          }else {
            print(paste0("Time to run data point ",j," was ",this_loop_runtime/86400," days"))
          }
          
          if(average_loop_runtime<60){
            print(paste0("Average data point run time is ",average_loop_runtime," seconds"))
          }else if(average_loop_runtime<3600){
            print(paste0("Average data point run time is  ",average_loop_runtime/60," minutes"))
          }else if(average_loop_runtime<86400){
            print(paste0("Average data point run time is ",average_loop_runtime/3600," hours"))
          }else {
            print(paste0("Average data point run time is ",average_loop_runtime/86400," days"))
          }
          
          if(average_loop_runtime<60){
            print(paste0("Fastest data point run time is ",min_loop_time," seconds"))
          }else if(average_loop_runtime<3600){
            print(paste0("Fastest data point run time is  ",min_loop_time/60," minutes"))
          }else if(average_loop_runtime<86400){
            print(paste0("Fastest data point run time is ",min_loop_time/3600," hours"))
          }else {
            print(paste0("Fastest data point run time is ",min_loop_time/86400," days"))
          }
          
          if(average_loop_runtime<60){
            print(paste0("Slowest data point run time is ",max_loop_time," seconds"))
          }else if(average_loop_runtime<3600){
            print(paste0("Slowest data point run time is ",max_loop_time/60," minutes"))
          }else if(average_loop_runtime<86400){
            print(paste0("Slowest data point run time is ",max_loop_time/3600," hours"))
          }else {
            print(paste0("Slowest data point run time is ",max_loop_time/86400," days"))
          }
          
          if(average_loop_runtime*(total_loops-curr_loop)<60){
            print(paste0("Estimated remaining run time is ",average_loop_runtime*(total_loops-curr_loop)," seconds"))
          }else if(average_loop_runtime*(total_loops-curr_loop)<3600){
            print(paste0("Estimated remaining run time is ",average_loop_runtime*(total_loops-curr_loop)/60," minutes"))
          }else if(average_loop_runtime*(total_loops-curr_loop)<86400){
            print(paste0("Estimated remaining run time is ",average_loop_runtime*(total_loops-curr_loop)/3600," hours"))
          }else {
            print(paste0("Estimated remaining run time is ",average_loop_runtime*(total_loops-curr_loop)/86400," days"))
          }
          
          if(min_loop_time*(total_loops-curr_loop)<60){
            print(paste0("Min remaining run time is ",min_loop_time*(total_loops-curr_loop)," seconds"))
          }else if(min_loop_time*(total_loops-curr_loop)<3600){
            print(paste0("Min remaining run time is ",min_loop_time*(total_loops-curr_loop)/60," minutes"))
          }else if(min_loop_time*(total_loops-curr_loop)<86400){
            print(paste0("Min remaining run time is ",min_loop_time*(total_loops-curr_loop)/3600," hours"))
          }else {
            print(paste0("Min remaining run time is ",min_loop_time*(total_loops-curr_loop)/86400," days"))
          }
          
          if(max_loop_time*(total_loops-curr_loop)<60){
            print(paste0("Max remaining run time is ",max_loop_time*(total_loops-curr_loop)," seconds"))
          }else if(max_loop_time*(total_loops-curr_loop)<3600){
            print(paste0("Max remaining run time is ",max_loop_time*(total_loops-curr_loop)/60," minutes"))
          }else if(max_loop_time*(total_loops-curr_loop)<86400){
            print(paste0("Max remaining run time is ",max_loop_time*(total_loops-curr_loop)/3600," hours"))
          }else {
            print(paste0("Max remaining run time is ",max_loop_time*(total_loops-curr_loop)/86400," days"))
          }
          
          last_loop_end <- Sys.time()
        }
      }
    }
  }
  
  end_time <- Sys.time()
  
  total_run_time <- end_time-start_time
  
  
  parameter_gradients_diff[!is.na(parameter_gradients_diff[,2]),]
  
  
}