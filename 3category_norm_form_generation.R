###########################################################

# Code to generate time series of normal form bifurcations
# prior to tipping for use in early warning signal analysis

# Users can specify from which normal form, how many, 
# and how long time series should be and the time series
# are outputted to csv files

# Usage:
# generate_ts(x, ts_length=1500, from='all', direction='all', r_min=-10, r_max=-1, r_diffs=8, f_range=c(0.01,0.2), h=1/12, detrend=TRUE, mix=FALSE)

# where
# x is the number of time series generate for each normal form (see 'from') and each direction (see 'direction') selected
# ts_length is the length of the time series
# from is the normal form to create the time series from and should be 'all', 'saddle', 
#		'pitchfork', or 'transcritical'
# direction specifies whether the time series should be 'towards' or 'away' from bifurcation
#		or remain a 'constant' distance away. By default 'all' generates x number of all 3
# r_min and r_max set the range for the starting value of the bifucation parameters
# r_diffs sets the difference between bifurcation parameter end points
#		for 'towards' time series the values of r increases towards 0
#		for 'away' time series the time series of r is reversed
#		for 'constant' time series r_diff is redundant and and the initial value of r is used
# f_range is the range of the standard deviation of noise default is 0.01 to 0.2
# h is the time step in the Euler-Maruyama method, default is 1/12 to simulate monthly time series
# detrend will remove the equilibrium state from the saddle node (since the other normal forms equilibrium is 0)
#		default is TRUE
# mix is used for blind testing, if TRUE will mix up the order of the time series

# time series are outputted to a 2 csv files labelled and time stamped accordingly
# the first contains the output from the time series
# the other contains labels for each time series, showing normal form, direction and starting and ending values of r

# Chris A. Boulton, UoE, UK		April 2026

###########################################################

generate_ts <- function(x, ts_length=1500, from='all', direction='all', r_min=-10, r_max=-1, r_diffs=8, f_range=c(0.01,0.2), h=1/12, detrend=TRUE, mix=FALSE) {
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
	
	if (direction == 'all') {
		tot_num <- tot_num*3
		directs <- c('towards','away','constant')
	} else if (direction %in% c('towards','away','constant')) {
		tot_num <- tot_num
		directs <- direction
	} else {
		print('"direction" must be either "all", "towards", "away", or "constant"')
		stop()
	}
	
	print(paste('Generating ',x,' time series of length ',ts_length,' from ',from,' normal form(s) moving in ',direction,' direction(s)', sep=''))

	# setting up arrays for storing data for csv files (labels used in for loops)
	r1_vals_csv <- rep(NA, tot_num) # the starting value of bifurcation parameter
	r2_vals_csv <- rep(NA, tot_num) # the ending value of bifurcation parameter
	ts_all <- array(NA, dim=c(tot_num,ts_length))
	norm_forms_csv <- rep(norm_forms, each=length(directs)*x) # label for which normal form is used
	directs_csv <- rep(rep(directs, each=x), length(norm_forms)) # label for direction
	
	# create bifurcation parameter time series first
	print('Creating bifurcation parameter time series...')
	r_differences <- runif(tot_num, 0, r_diffs)
	r_ends <- runif(tot_num, r_min, r_max)
	r_starts <- r_ends-r_differences
	r_ts <- array(NA, dim=c(tot_num,ts_length))
	for (i in 1:tot_num) {
		r_ts[i,] <- seq(r_starts[i], r_ends[i], (r_ends[i]-r_starts[i])/(ts_length-1))
	}
	
	# sample standard deviation of noise
	f <- runif(tot_num, f_range[1], f_range[2])
	
	# create time series for each norm_form and direction combination needed
	print('Creating time series...')
	for (i in 1:length(norm_forms_csv)) {

		# default r_ts is set up for towards so need to change them for the others
		if (directs_csv[i] == 'away') {
			r_ts[i,] <- rev(r_ts[i,])
		}
		if (directs_csv[i] == 'constant') {
			r_ts[i,] <- r_ts[i,1]
		}
	
		# now generate time series based on which normal form
		ts <- rep(NA, ts_length)

		# saddle node
		if (norm_forms_csv[i] == 'saddle') {
			ts[1] <- -sqrt(-r_ts[i,1])
			for (t in 2:ts_length) {
				ts[t] <- ts[t-1] + h*(r_ts[i,t] + ts[t-1]^2) + sqrt(h)*rnorm(1, sd=f[i])
			}
			if (detrend==TRUE) { # detrending only needed for saddle node
				ts <- ts - -sqrt(-r_ts[i,])
			}
		}

		
		# pitchfork
		if (norm_forms_csv[i] == 'pitchfork') {
			ts[1] <- 0
			for (t in 2:ts_length) {
				ts[t] <- ts[t-1] + h*(r_ts[i,t]*ts[t-1] - ts[t-1]^3) + sqrt(h)*rnorm(1, sd=f[i])
			}
		}

		# trancritical
		if (norm_forms_csv[i] == 'transcritical') {
			ts[1] <- 0
			for (t in 2:ts_length) {
				ts[t] <- ts[t-1] + h*(r_ts[i,t]*ts[t-1] - ts[t-1]^2) + sqrt(h)*rnorm(1, sd=f[i])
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
	direct <- directs_csv[inds]
	r_start <- r1_vals_csv[inds]
	r_end <- r2_vals_csv[inds]
	filedate <- format(Sys.time(), "%Y%m%d_%H%M%S")
	
	csv1 <- ts_all[inds,]
	csv2 <- cbind(norm_form,direct,r_start,r_end)
	
	write.csv(csv1, file=paste('3category_norm_form_',x,'_',ts_length,'_',from,'_',direction,'_',filedate,'.csv',sep=''))
	write.csv(csv2, file=paste('3category_norm_form_info_',x,'_',ts_length,'_',from,'_',direction,'_',filedate,'.csv',sep=''))
	
	print(paste('Files created with date and time: ',filedate,' suffix',sep=''))
}





