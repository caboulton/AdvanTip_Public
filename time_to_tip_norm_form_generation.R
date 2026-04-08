###########################################################

# Code to generate time series of normal form bifurcations
# prior to tipping for use in early warning signal analysis

# Users can specify from which normal form, how many, 
# and how long time series should be and the time series
# are outputted to csv files

# Usage:
# generate_ttt_ts(x, ts_length=1500, from='all', far=1600, close=100, r_min=-10, r_max=-1, f_range=c(0.01,0.2), h=1/12, detrend=TRUE, mix=FALSE)

# where
# x is the number of time series generate for each normal form (see 'from'), ideally this should be a multiple of (far-close)/100 for an even spread of sampling
# ts_length is the length of the time series
# from is the normal form to create the time series from and should be 'all', 'saddle', 
#		'pitchfork', or 'transcritical', by default is set to 'all' and generates x amount for all 3
# far and close set the largest and smallest distance to tipping generated - both must be a multiple of 100
# r_min and r_max set the range for the ending value of the bifucation parameters
# f_range is the range of the standard deviation of noise default is 0.01 to 0.2
# h is the time step in the Euler-Maruyama method, default is 1/12 to simulate monthly time series
# detrend will remove the equilibrium state from the saddle node (since the other normal forms equilibrium is 0)
#		default is TRUE
# mix is used for blind testing, if TRUE will mix up the order of the time series

# time series are outputted to a 2 csv files labelled and time stamped accordingly
# the first contains the output from the time series
# the other contains labels for each time series, showing normal form, distance to tipping, and starting and ending values of r

# Chris A. Boulton, UoE, UK		April 2026

###########################################################

generate_ttt_ts <- function(x, ts_length=1500, from='all', far=1600, close=100, r_min=-10, r_max=-1, f_range=c(0.01,0.2), h=1/12, detrend=TRUE, mix=FALSE) {
	if (from == 'all') {
		tot_num <- x*3
		norm_forms <- c('saddle','pitchfork','transcritical')
	} else if (from %in% c('saddle','pitchfork','transcritical')) {
		tot_num <- x
		norm_forms <- from
	} else {
		print('"from" must be either "all", "saddle", "pitchfork", or "transcritical"')
		stop()
	}
	
	if (far %% 100 != 0 || close %% 100 != 0) {
		print('"far" and "close" must be a multiple of 100')
		stop()
	}
	
	n_bins <- (far - close)/100
	if (x %% n_bins != 0) {
		print(paste('Function samples distances in multiples of 100, "x" is not a multiple of the number of bins this would create and so less series will be generated for ',far-100,' to ',far,' bin', sep=''))
	}
	
	print(paste('Generating ',x,' time series of length ',ts_length,' from ',from,' normal form(s) tipping in ',far,' to ',close,' time points', sep=''))

	# setting up arrays for storing data for csv files (labels used in for loops)
	r1_vals_csv <- rep(NA, tot_num) # the starting value of bifurcation parameter
	r2_vals_csv <- rep(NA, tot_num) # the ending value of bifurcation parameter
	ts_all <- array(NA, dim=c(tot_num,ts_length))
	norm_forms_csv <- rep(norm_forms, each=x) # label for which normal form is used
	
	# create bifurcation parameter time series first
	# sampling is done in blocks of 100 distances to resample equally if tipping occurs or r starts below -15 which can cause some strange behaviour if tipping is also far away
	print('Creating bifurcation parameter time series...')
	
	l <- length(norm_forms)
	time_to_tips <- array(NA, dim=c(x,l))
	r_ends <- array(NA, dim=c(x,l))
	grads <- array(NA, dim=c(x,l))
	r_starts <- array(NA, dim=c(x,l))
	cuts <- seq(close, far, 100)
	series_per_bin <- x/n_bins
	for (i in 1:l) {
		c <- 0
		while (c < x) {
			c <- c + 1
			cut_range <- cuts[c(floor((c-1)/series_per_bin)+1,floor((c-1)/series_per_bin)+2)]
			time_to_tips[c,i] <- runif(1, cut_range[1], cut_range[2])
			r_ends[c,i] <- runif(1, r_min, r_max)
			grads[c,i] <- -r_ends[c,i]/time_to_tips[c,i]
			r_starts[c,i] <- r_ends[c,i]-grads[c,i]*ts_length
			if (r_starts[c,i] < -15) {
				c <- c - 1
			}
		}
	}
	
	r_ts <- array(NA, dim=c(tot_num,ts_length))
	time_to_tips_all <- rep(NA, tot_num)
	c <- 0
	for (j in 1:l) {
		for (i in 1:x) {
			c <- c + 1
			r_ts[c,] <- seq(r_starts[i,j],r_ends[i,j],length.out=ts_length)
			time_to_tips_all[c] <- time_to_tips[i,j]
		}
	}
	
	# sample standard deviation of noise
	f <- runif(tot_num, f_range[1], f_range[2])
	
	# create time series for each norm_form needed
	# tipped check to see if a series has tipped and if so to resample
	print('Creating time series...')
	
	for (i in 1:length(norm_forms_csv)) {
    	tipped <- TRUE
    	while (tipped == TRUE) {
      		ts <- rep(NA, ts_length)
      
      		# saddle node
      		if (norm_forms_csv[i] == 'saddle') {
        		ts[1] <- -sqrt(-r_ts[i, 1])
        	
        		for (t in 2:ts_length) {
          			ts[t] <- ts[t-1] + h*(r_ts[i,t] + ts[t-1]^2) + sqrt(h)*rnorm(1, sd=f[i])
          		}
        		if (detrend == TRUE) {
        			ts <- ts + sqrt(-r_ts[i,])
        		}
      		}
      		
      		# pitchfork
      		if (norm_forms_csv[i] == 'pitchfork') {
        		ts[1] <- 0
        		for (t in 2:ts_length) {
          			ts[t] <- ts[t-1] + h*(r_ts[i,t]*ts[t-1] - ts[t-1]^3) + sqrt(h)*rnorm(1, sd=f[i])
          		}
      		}
      	
      		# transcritical
      		if (norm_forms_csv[i] == 'transcritical') {
        		ts[1] <- 0
        		for (t in 2:ts_length) {
          			ts[t] <- ts[t-1] + h*(r_ts[i,t]*ts[t-1] - ts[t-1]^2) + sqrt(h)*rnorm(1, sd=f[i])
          		}
      		}

      		if (!is.na(ts[ts_length])) {
        		tipped <- FALSE
      		} else {
        		print(paste('Tipping detected for ',norm_forms_csv[i],' that was ',time_to_tips_all[i],' away from tipping. Resampling...',sep=''))
        	
        		# Resample r parameters for this series keeping same bin
        		bin_i <- ((i - 1) %% n_bins) + 1
        		cut_range <- cuts[c(bin_i, bin_i + 1)]
        		r_start_ok <- FALSE
        	
        		while (!r_start_ok) {
          			time_to_tip_temp <- runif(1, cut_range[1], cut_range[2])
          			r_end_temp <- runif(1, r_min, r_max)
          			grad_temp <- -r_end_temp/time_to_tip_temp
          			r_start_temp <- r_end_temp-grad_temp*ts_length
          		
          			if (r_start_temp >= -15) {
            			r_start_ok <- TRUE
            			time_to_tips_all[i] <- time_to_tip_temp
            			r_ts[i, ] <- seq(r_start_temp, r_end_temp, length.out = ts_length)
          			}
        		}
        		f[i] <- runif(1, f_range[1], f_range[2])
      		}
    	}

		ts_all[i,] <- ts
		r1_vals_csv[i] <- r_ts[i,1]
		r2_vals_csv[i] <- r_ts[i,ts_length]
  	}

	if (mix == TRUE) {
		inds <- sample(tot_num)
	} else {
		inds <- 1:tot_num
	}
	
	norm_form <- norm_forms_csv[inds]
	time_to_tip <- time_to_tips_all[inds]
	r_start <- r1_vals_csv[inds]
	r_end <- r2_vals_csv[inds]
	filedate <- format(Sys.time(), "%Y%m%d_%H%M%S")
	
	csv1 <- ts_all[inds,]
	csv2 <- cbind(norm_form,time_to_tip,r_start,r_end)
	
	write.csv(csv1, file=paste('time_to_tip_norm_form_',x,'_',ts_length,'_',from,'_',filedate,'.csv',sep=''))
	write.csv(csv2, file=paste('time_to_tip_norm_form_info_',x,'_',ts_length,'_',from,'_',filedate,'.csv',sep=''))
	
	print(paste('Files created with date and time: ',filedate,' suffix',sep=''))
}
