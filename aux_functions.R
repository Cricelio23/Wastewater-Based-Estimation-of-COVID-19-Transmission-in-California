


# Function to do better plots
ggplot_details = function(plt,fontsize,leg_pos_y=0.94){
  plt + scale_x_date(expan = expansion(mult = 0, add = 0),  breaks = "2 months",labels = date_format("%b %d %y"))+
    #xlab("Month of Test Result")+
    theme_bw() +
    theme(axis.text.x = element_text(size=fontsize, angle = 45, hjust = 1,vjust=1),
          axis.text.y = element_text(size=fontsize),
          legend.key.size = unit(1, 'cm'), #change legend key size
          legend.key.height = unit(1, 'cm'), #change legend key height
          legend.key.width = unit(1, 'cm'), #change legend key width
          #legend.title = element_text("",size=fontsize), #change legend title font size
          legend.text = element_text(size=fontsize), #change legend text font size
          legend.position = "inside",
          legend.position.inside = c(0.5,leg_pos_y)
    )  # Change the position
}
second_axis = function(plt,fontsize){
  plt +
    theme(text = element_text(size=fontsize),
          axis.text.y = element_text(size=fontsize),
          axis.line = element_line(colour = "black"),
          #panel.grid = element_line(colour = "grey50"),
          #panel.grid.minor = element_line(colour = "grey"),
          panel.border = element_blank(),
          panel.background = element_blank(),
          axis.title.y.left=element_text(color="black",size=fontsize),
          axis.text.y.left=element_text(color="black",size=fontsize),
          axis.title.y.right=element_text(color="blue",size=fontsize),
          axis.text.y.right=element_text(color="blue",size=fontsize)
    )
}

# Rt calculation

rt_cori = function(Covid19){
  #Create time sequence by day
  date_time_complete <- data.frame(dates=seq(from=min(Covid19$dates,na.rm=T), to=max(Covid19$dates,na.rm=T),by="day") )
  #Merge initial data with new time sequence
  Covid19 <- merge(date_time_complete,as.data.frame(Covid19),by = "dates",all.x = T)
  Covid19$I = na.approx(Covid19$I,na.rm=F, rule= 2,f=1)#na.approx(Covid19$I,na.rm=F, rule= 1:2,f=0)
  #The expected value is at 8 days and the maximum infectivity is at 5.5 days, decaying near zero after 20 days.
  res <- estimate_R(incid = as.data.frame(Covid19), method = "parametric_si",
                    config = make_config(list(mean_si = 6.84,std_si = 4.48)))#6.84,std_si = 4.48 0.7486
  n_days = 25
  n_delay = 7 # 
  out = res$R
  out$I = res$I[-(1:7)]
  
  out = out[n_days:dim(out)[1],] # No compute the first n_days days
  out$Date = res$dates[(n_days+n_delay):(length(res$dates))] # 25+8-1
  out$Date_per = res$dates[(n_days+n_delay):length(res$dates)] # 25+7
  out$County = county
  out = out %>% #select(all_of(c("Date","I","County","Median(R)"))) %>%
    rename("Rt"= "Median(R)")
  return(out)
}

rt_ern = function(data, county,scaling.factor){
  ww_county = data %>% filter(County == county)     # WW data
  # Population served for each plant
  plants_pop_served = ww_county %>% distinct(wwtp_name,population_served)
  # Add data for the first plant (highest population served)
  plant1 = plants_pop_served %>% arrange(desc(population_served)) %>%
    pull(wwtp_name) %>% head(1)
  
  ww.conc = ww_county %>% mutate(Date = as.Date(Date)) %>% 
    filter(dplyr::between(Date,as.Date(start_date_ana),as.Date(last_day_tpr)), wwtp_name == plant1 )

  
  # Scaling factor
  #scaling.factor = mean(ww.conc$positive_tests / ww.conc$NPMMoV_norm_1,na.rm=T)
  ww.conc = ww.conc %>% select(date = Date, value = Plant1 )
  
  #As this example uses the SARS-CoV-2 virus, we can define fecal shedding and generation interval as the following:
  dist.fec = ern::def_dist(
    dist = "gamma",
    mean = 12.90215,#6.7,
    mean_sd = 1.136829,
    shape = 1.759937,
    shape_sd = 0.2665988,
    max = 33
  )
  # generation interval
  dist.gi  = ern::def_dist(
    dist = "gamma",
    mean = 6.84,
    mean_sd = 0.7486,
    shape = 2.39,
    shape_sd = 0.3573,
    max = 15
  )
  
  span = 21
  len_data = ww.conc %>% drop_na(value) %>% dim()
  span = span/len_data[1] # Fraction of data to use 
  # Initializing smoothing parameters
  prm.smooth = list(method = 'loess',  # smoothing method
                    align  = 'center', # smoothing alignment
                    span   = span#,     # smoothing span (used for loess smoothing only)
                    #floor  = 5         # minimum smoothed concentration value
                    # (optional, LOESS smoothing only)
  )
  
  
  # Run the estimation of Rt based on the wastewater data
  x = estimate_R_ww(
    ww.conc        = ww.conc,
    dist.fec       = dist.fec,
    dist.gi        = dist.gi,
    #scaling.factor = scaling.factor,
    prm.smooth     = prm.smooth,
    #prm.R          = prm.R,
    silent   = TRUE
  )
  
  #plot_diagnostic_ww(x)
  # Rt estimates
  out2 = x$R
  out2$County = county
  out2 = out2 %>% rename(Date=date)
  return(out2)
}
