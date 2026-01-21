rm(list = ls())
library(ggplot2)
library(dplyr)
library(plyr)
library(extraDistr)
library(lmerTest)
library(patchwork)
library(viridis)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Theme for plots
# Create the three plots from your existing code
my_theme <- theme_minimal() +
  theme(
    # Increase tag size
    plot.tag = element_text(size = 20),
    # Increase axis title size
    axis.title = element_text(size = 12),
    # Increase tick label size
    axis.text = element_text(size = 10),
    # Remove panel border
    panel.border = element_blank(),
    # White background
    panel.background = element_rect(fill = 'white', color = NA),
    # Grid lines
    panel.grid.major = element_line(linewidth = 0.3, linetype = 1, colour = 'grey'),
    # Remove minor grid lines
    panel.grid.minor = element_blank()
  )


#create figure 1 -----------------

simulate_experiment_figure1 <-  function(morph_levels,mean_model,diffusion_constant,
                                 boundary,num_subjects,trials_per_level,
                                 slope_mean,slope_noise,
                                 shift_mean,shift_noise){
  #simulate subjects
  slopes = rnorm(num_subjects,mean = slope_mean,sd = slope_noise)
  shifts = c(0.4,0.67,1.15,1.34,1.6)
  
  #initialize empty dataframes
  df_for_plot = data.frame(subject=integer(),xseq=double(),yseq=double())
  experiment_data = data.frame(subject=integer(),morph_level=double(),p=double(),
                               PSE = double, rt = double())
  #run simulate experiment data  
  for (sub in c(1:num_subjects)){
    # alter psychometric model
    cur_model = mean_model
    cur_model$coefficients[2] = slopes[sub]
    cur_model$coefficients[1] = (-cur_model$coefficients[2]/2)*shifts[sub] #the factor alters the model's
    #predict sequances for plot
    xseq = seq(0,1,len = 100)
    yseq = predict(cur_model,data.frame(morph_levels = xseq),type = 'response')
    dat1 = data.frame(subject = seq(sub,sub,len = num_subjects)
                      ,xseq = xseq, yseq = yseq)
    df_for_plot = rbind(df_for_plot,dat1)
    predictions = predict(cur_model,data.frame(morph_levels = morph_levels),type = 'response')
    #calculate PSE
    intercept_coef <-coef(cur_model)[1]
    slope_coef <- coef(cur_model)[2]
    PSE <- (log(0.5/(1-0.5))-intercept_coef)/slope_coef
    #Calculate RT based on probability
    for (i in c(1:length(predictions))){
      p = predictions[i]
      if (p <= 0.5){
        p = 1-p
      }
      #use drift-diffusion equation
      drift_rate = 2*p-1
      mean_rt = boundary/abs(drift_rate)+0.00001 #add a small number to avoid division by zero
      rt = 500+rwald(trials_per_level,mean_rt,boundary^2/diffusion_constant)
      mini_df = data.frame(subject = sub,morph_level = morph_levels[i],
                           p = predictions[i],PSE = PSE,
                           rt = rt)
      experiment_data = rbind(experiment_data,mini_df)
    }
  }
  return(list(df_for_plot,experiment_data))
}

#constants:
morph_levels = seq(0,1,len = 9)
mean_p = c(0.005,0.015,0.035,0.15,0.5,0.85,0.965,0.985,0.995) #Values based on previous experiment, but not really important as it is just for a first model that will then be changed according to parameter values
mean_model = glm(mean_p~morph_levels, family = binomial(logit))#fit logistic model
diffusion_constant = 0.5
boundary = 5
num_subjects = 5
trials_per_level = 8  

# mean and variance of normal distributions:
slope_mean = 10 
slope_noise = 0 #(based on variance in real experiment)
shift_mean = 1 #no shift at all
shift_noise = .6 # just random

lis = simulate_experiment_figure1(morph_levels,mean_model,diffusion_constant,boundary,
                          num_subjects,trials_per_level,slope_mean,slope_noise,
                          shift_mean,shift_noise)

df_for_plot = lis[[1]]
# plot experiment  data psychometric curve
mean_df = ddply(df_for_plot, c('xseq'),summarise,
                mean_y = mean(yseq))

experiment_data = lis[[2]]
# Create PSE points dataframe
pse_points = data.frame(
  subject = unique(experiment_data$subject),
  PSE = tapply(experiment_data$PSE, experiment_data$subject, mean)
)
pse_points$y = 50  # PSE is always at 50% point


p1 = ggplot(df_for_plot, aes(x = xseq*100, y = yseq*100)) +
  geom_line(aes(group = subject), alpha = 1) +
  geom_point(data = pse_points, 
             aes(x = PSE*100, y = y), 
             color = "red",
             size = 3) +
  xlab('Objective Category Level (% Category 1)') +
  ylab("Participants' Choices (% Category 1)") +
  my_theme +
  labs(tag = "a")

#plot_RT_pyramids
agg_data = ddply(experiment_data,
                 c('subject','morph_level'),
                 summarise,
                 rt = mean(rt),
                 sd_rt = sd(rt),
                 PSE = mean(PSE))
agg_data_forplot = ddply(agg_data,
                        c('morph_level'),
                        summarise,
                        meanRT = mean(rt),
                        sdRT = sd(rt))  
agg_data$subject = factor(agg_data$subject)

p2 = ggplot(agg_data, aes(x = morph_level*100, y = rt)) +
  geom_line(data = agg_data_forplot, aes(x = morph_level*100, y = meanRT),
            color = 'red', linewidth = 2) +
  geom_line(aes(group = subject)) +
  xlab('Objective Category Level') +
  ylab('Response Times') +
  my_theme +
  labs(tag = "b")

# plot shifted RT pyramids
agg_data$shifted_morph_level = 
  agg_data$morph_level - (agg_data$PSE - 0.5)
agg_data_forplot = ddply(agg_data,
                       c('shifted_morph_level'),
                       summarise,
                       meanRT = mean(rt),
                       sdRT = sd(rt))  
agg_data$subject = factor(agg_data$subject)

p3 = ggplot(agg_data, aes(x = shifted_morph_level*100, y = rt)) +
  geom_line(data = agg_data_forplot, aes(x = shifted_morph_level*100, y = meanRT),
            color = 'red', linewidth = 2) +
  geom_line(aes(group = subject)) +
  xlab('Corrected Category Levels') +
  ylab('Response Times') +
  my_theme +
  labs(tag = "c")

# Combine plots side by side
combined_plot = p1 + p2 + p3 +
  plot_layout(ncol = 3)

# Display the combined plot
combined_plot

# Save the combined plot with high resolution
# ggsave("Figure1.png", 
#        combined_plot, 
#        width = 12,      # inches
#        height = 4,      # inches
#        dpi = 300)       # print-quality resolution


# Systematic simulations

# Function to simulate one experiment
simulate_experiment <-  function(morph_levels,mean_model,diffusion_constant,
                                 boundary,num_subjects,trials_per_level,
                                 slope_mean,slope_noise,
                                 shift_mean,shift_noise){
  #simulate subjects
  slopes = rnorm(num_subjects,mean = slope_mean,sd = slope_noise)
  shifts = rnorm(num_subjects,mean = shift_mean,sd = shift_noise)
  
  #initialize empty dataframes
  df_for_plot = data.frame(subject=integer(),xseq=double(),yseq=double())
  experiment_data = data.frame(subject=integer(),morph_level=double(),p=double(),
                               PSE = double, rt = double())
  #run simulate experiment data  
  for (subject_idx in c(1:num_subjects)){
    # alter psychometric model
    cur_model = mean_model
    cur_model$coefficients[2] = slopes[subject_idx]
    cur_model$coefficients[1] = (-cur_model$coefficients[2]/2)*shifts[subject_idx] #the factor alters the model's
    
    #predict sequances for plot
    xseq = seq(0,1,len = 100)
    yseq = predict(cur_model,data.frame(morph_levels = xseq),type = 'response')

    dat1 = data.frame(subject = seq(subject_idx,subject_idx,len = num_subjects)
                      ,xseq = xseq, yseq = yseq)
    df_for_plot = rbind(df_for_plot,dat1)
    predictions = predict(cur_model,data.frame(morph_levels = morph_levels),type = 'response')
    #calculate PSE
    intercept_coef <-coef(cur_model)[1]
    slope_coef <- coef(cur_model)[2]
    PSE <- (log(0.5/(1-0.5))-intercept_coef)/slope_coef
    #Calculate RT based on probability
    for (i in c(1:length(predictions))){
      p = predictions[i]
      if (p <= 0.5){
        p = 1-p
      }
      #use drift-diffusion equation
      drift_rate = 2*p-1
      mean_rt = boundary/abs(drift_rate)
      rt = 500+rwald(trials_per_level,mean_rt,boundary^2/diffusion_constant)
      mini_df = data.frame(subject = subject_idx,morph_level = morph_levels[i],
                           p = predictions[i],PSE = PSE,
                           rt = rt)
      experiment_data = rbind(experiment_data,mini_df)
    }
  }
  return(list(df_for_plot,experiment_data))
}
#constants:
morph_levels = seq(0,1,len = 9)
mean_p = c(0.005,0.015,0.035,0.15,0.5,0.85,0.965,0.985,0.995) #Values based on previous experiment, but not really important as it is just for a template model that will then be changed according to parameter values (slos)
mean_model = glm(mean_p~morph_levels, family = binomial(logit))#fit logistic model
diffusion_constant = 0.5
boundary = 5
num_subjects = 100
trials_per_level = 8  
slope_mean = 12.5
shift_mean = 1

# Simulate one experiment and test both methods - not shifted morph levels and shifted morph levels
slope_noise = 0
shift_noise = 0.5
test_lis = simulate_experiment(morph_levels,mean_model,diffusion_constant,
                               boundary,num_subjects,trials_per_level,
                               slope_mean,slope_noise,
                               shift_mean,shift_noise)
test_df_for_plot = test_lis[[1]]
test_df = test_lis[[2]]

mean_df = ddply(test_df_for_plot, c('xseq'),summarise,
                mean_y = mean(yseq))

experiment_data = test_lis[[2]] 
# Create PSE points dataframe
pse_points = data.frame(
  subject = unique(experiment_data$subject),
  PSE = tapply(experiment_data$PSE, experiment_data$subject, mean)
)
pse_points$y = 50  # PSE is always at 50% point


p1 = ggplot(test_df_for_plot, aes(x = xseq*100, y = yseq*100)) +
  geom_line(aes(group = subject), alpha = 1) +
  geom_point(data = pse_points, 
             aes(x = PSE*100, y = y), 
             color = "red",
             size = 3) +
  xlab('Objective Category Level (% Category 1)') +
  ylab("Participants' Choices (% Category 1)") +
  my_theme +
  labs(tag = "a")
p1

experiment_data$PSE
experiment_data$morph_level
not_shifted_ambiguity = abs(experiment_data$morph_level -  0.5)
not_shifted_ambiguity
model_not_shifted = lmer(rt ~ not_shifted_ambiguity + (1|subject), 
                          data = experiment_data)
shifted_ambiguity = abs(experiment_data$morph_level - experiment_data$PSE)
shifted_morph_level = experiment_data$morph_level - (experiment_data$PSE - 0.5)
model_shifted = lmer(rt ~ shifted_ambiguity + (1|subject), data = experiment_data)
BIC_not_shifted = BIC(model_not_shifted)
BIC_shifted = BIC(model_shifted)
BIC_not_shifted
BIC_shifted


#Systematically simulate experiments with different PSE variablility and slope noise 
#and test both methods - not shifted morph levels and shifted morph levels

# Initialize results dataframe

num_simulations_per_cell = 250
# Slope noise ranges between 0 and 9 with 10 steps
slope_noise_values = seq(0, 9, by=1)  # Range of slope noise values to test
slope_noise_values
# Shift noise ranges between 0 and 0.5 with 10 steps
shift_noise_values = seq(0, 0.5, by=0.5/9)  # Range of shift noise values to test
shift_noise_values
simulations_results = data.frame(slope_noise = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                shift_noise = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                BIC_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                BIC_not_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                BIC_poly_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                BIC_poly_not_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                slope_coef_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                slope_coef_not_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                coef_1_poly_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                coef_1_poly_not_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                coef_2_poly_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)),
                                coef_2_poly_not_shifted = seq(0,0,len = num_simulations_per_cell*length(slope_noise_values)*length(shift_noise_values)))
nrow(simulations_results)

counter = 1
for (slope_noise in slope_noise_values){
  for (shift_noise in shift_noise_values){
    for (simulation in c(1:num_simulations_per_cell)){
      lis = simulate_experiment(morph_levels,mean_model,diffusion_constant,
                                boundary,num_subjects,trials_per_level,
                                slope_mean,slope_noise,
                                shift_mean,shift_noise)
      print(paste("slope_noise:", slope_noise, "shift_noise:", shift_noise, "simulation:", simulation))
      experiment_data = lis[[2]]
      # Fit glmm with gamma distribution for RT
      not_shifted_ambiguity = abs(experiment_data$morph_level -  0.5)
      shifted_ambiguity = abs(experiment_data$morph_level - experiment_data$PSE)
      shifted_morph_level = experiment_data$morph_level - (experiment_data$PSE - 0.5)
      tryCatch({
        model_not_shifted = glmer(rt ~ not_shifted_ambiguity + (1|subject), 
                               data = experiment_data, family = inverse.gaussian(link = "log"))
        model_shifted = glmer(rt ~ shifted_ambiguity + (1|subject), data = experiment_data, 
                            family = inverse.gaussian(link = "log"))

        BIC_not_shifted = BIC(model_not_shifted)
        BIC_shifted = BIC(model_shifted)
        slope_coef_not_shifted = fixef(model_not_shifted)[2]
        slope_coef_shifted = fixef(model_shifted)[2]
      }, error = function(e) {
        # If model fitting fails, set values to NA
        BIC_not_shifted <<- NA
        BIC_shifted <<- NA
        slope_coef_not_shifted <<- NA
        slope_coef_shifted <<- NA
        print(paste("Error in model fitting:", e$message))
      })
      # Fit polynomial models
      tryCatch({
        poly_model_not_shifted = glmer(rt ~ poly(morph_level,2) + (1|subject),
                                      data = experiment_data,
                                      family = inverse.gaussian(link = "log"))
        poly_model_shifted = glmer(rt ~ poly(shifted_morph_level,2) + (1|subject),
                                  data = experiment_data,
                                  family = inverse.gaussian(link = "log"))
        
        BIC_poly_not_shifted = BIC(poly_model_not_shifted)
        BIC_poly_shifted = BIC(poly_model_shifted)
        coef_1_poly_not_shifted = fixef(poly_model_not_shifted)[2]
        coef_1_poly_shifted = fixef(poly_model_shifted)[2]
        coef_2_poly_not_shifted = fixef(poly_model_not_shifted)[3]
        coef_2_poly_shifted = fixef(poly_model_shifted)[3]
        
      }, error = function(e) {
        # If model fitting fails, set values to NA
        BIC_poly_not_shifted <<- NA
        BIC_poly_shifted <<- NA
        coef_1_poly_not_shifted <<- NA
        coef_1_poly_shifted <<- NA
        coef_2_poly_not_shifted <<- NA
        coef_2_poly_shifted <<- NA
        print(paste("Error in polynomial model fitting:", e$message))
      })
      
      # add to results
      simulations_results$slope_noise[counter] = slope_noise
      simulations_results$shift_noise[counter] = shift_noise
      simulations_results$BIC_shifted[counter] = BIC_shifted
      simulations_results$BIC_not_shifted[counter] = BIC_not_shifted
      simulations_results$BIC_poly_shifted[counter] = BIC_poly_shifted
      simulations_results$BIC_poly_not_shifted[counter] = BIC_poly_not_shifted
      simulations_results$slope_coef_shifted[counter] = slope_coef_shifted
      simulations_results$slope_coef_not_shifted[counter] = slope_coef_not_shifted
      simulations_results$coef_1_poly_shifted[counter] = coef_1_poly_shifted
      simulations_results$coef_1_poly_not_shifted[counter] = coef_1_poly_not_shifted
      simulations_results$coef_2_poly_shifted[counter] = coef_2_poly_shifted
      simulations_results$coef_2_poly_not_shifted[counter] = coef_2_poly_not_shifted
      counter = counter+1
    }
  }
}

# Save simulations results
# write.csv(simulations_results, file = "simulations_results_0708.csv")
save(simulations_results, file = "simulations_results_0708.RData")
load("simulations_results_0708.RData")

simulations_results$delta_BIC = -(simulations_results$BIC_shifted - simulations_results$BIC_not_shifted)
simulations_results$delta_BIC_poly = -(simulations_results$BIC_poly_shifted - simulations_results$BIC_poly_not_shifted)


# Calculate how many times the model with shifted morph levels is better than the model with not shifted morph levels
simulations_results$shifted_better = simulations_results$BIC_shifted < simulations_results$BIC_not_shifted
simulations_results$poly_shifted_better = simulations_results$BIC_poly_shifted < simulations_results$BIC_poly_not_shifted

percentage_shifted_better = mean(simulations_results$shifted_better, na.rm = TRUE) #81 percent of the time the model with shifted morph levels is better than the model with not shifted morph levels
percentage_poly_shifted_better = mean(simulations_results$poly_shifted_better, na.rm = TRUE) #percentage for polynomial models
#Mean of percentage_shifted_better and percentage_poly_shifted_better
mean(c(percentage_shifted_better,percentage_poly_shifted_better))

#Calculate how many times the model with shifted morph levels is better than the model with not shifted morph levels when the shift noise is larger than 0
percentage_shifted_better_shift_noise_0.1 = mean(simulations_results$shifted_better[simulations_results$shift_noise > 0.1], na.rm = TRUE) #90 percent of the time the model with shifted morph levels is better than the model with not shifted morph levels when the shift noise is larger than 0
percentage_poly_shifted_better_shift_noise_0.1 = mean(simulations_results$poly_shifted_better[simulations_results$shift_noise > 0.1], na.rm = TRUE) #percentage for polynomial models
#Mean of percentage_shifted_better_shift_noise_0.05 and percentage_poly_shifted_better_shift_noise_0.05
mean(c(percentage_shifted_better_shift_noise_0.1,percentage_poly_shifted_better_shift_noise_0.1))

# Get mean delta BIC for both models
mean(simulations_results$delta_BIC[simulations_results$shift_noise > 0], na.rm = TRUE)
mean(simulations_results$delta_BIC_poly[simulations_results$shift_noise > 0], na.rm = TRUE)

# Calculate summary statistics for delta BIC by shift_noise
sum_results_shift = ddply(simulations_results,
                   c('shift_noise'),
                   summarise,
                   meanDeltaBIC = mean(delta_BIC, na.rm = TRUE),
                   sdDeltaBIC = sd(delta_BIC, na.rm = TRUE),
                   meanDeltaBICPoly = mean(delta_BIC_poly, na.rm = TRUE),
                   sdDeltaBICPoly = sd(delta_BIC_poly, na.rm = TRUE))

# Plot delta BIC as function of shift noise with error bars - Linear
p4_linear = ggplot(sum_results_shift, aes(x = shift_noise)) +
  geom_point(aes(y = meanDeltaBIC)) +
  geom_line(aes(y = meanDeltaBIC)) +
  geom_errorbar(aes(ymin = meanDeltaBIC - sdDeltaBIC/sqrt(nrow(simulations_results)/nrow(sum_results_shift)),
                    ymax = meanDeltaBIC + sdDeltaBIC/sqrt(nrow(simulations_results)/nrow(sum_results_shift))),
                width = 0.02, color = "royalblue") +
  xlab(expression(paste(gamma, " Variance"))) +
  ylab(expression(paste(Delta,"BIC"))) +
  scale_color_manual(values = "royalblue") +
  my_theme+ labs(tag = "a")

# Plot delta BIC as function of shift noise with error bars - Polynomial
p4_poly = ggplot(sum_results_shift, aes(x = shift_noise)) +
  geom_point(aes(y = meanDeltaBICPoly)) +
  geom_line(aes(y = meanDeltaBICPoly)) +
  geom_errorbar(aes(ymin = meanDeltaBICPoly - sdDeltaBICPoly/sqrt(nrow(simulations_results)/nrow(sum_results_shift)),
                    ymax = meanDeltaBICPoly + sdDeltaBICPoly/sqrt(nrow(simulations_results)/nrow(sum_results_shift))),
                width = 0.02, color = "royalblue") +
  xlab(expression(paste(gamma, " Variance"))) +
  ylab(expression(paste(Delta,"BIC"))) +
  scale_color_manual(values = "royalblue") +
  my_theme+ labs(tag = "b")

sum_results_slope = ddply(simulations_results,
                   c('slope_noise'),
                   summarise,
                   meanDeltaBIC = mean(delta_BIC, na.rm = TRUE),
                   sdDeltaBIC = sd(delta_BIC, na.rm = TRUE),
                   meanDeltaBICPoly = mean(delta_BIC_poly, na.rm = TRUE),
                   sdDeltaBICPoly = sd(delta_BIC_poly, na.rm = TRUE))
# Plot delta BIC as function of slope noise with error bars - Linear
p5_linear = ggplot(sum_results_slope, aes(x = slope_noise)) +
  geom_point(aes(y = meanDeltaBIC)) +
  geom_line(aes(y = meanDeltaBIC)) +
  geom_errorbar(aes(ymin = meanDeltaBIC - sdDeltaBIC/sqrt(nrow(simulations_results)/nrow(sum_results_slope)),
                    ymax = meanDeltaBIC + sdDeltaBIC/sqrt(nrow(simulations_results)/nrow(sum_results_slope))),
                width = 0.02, color = "royalblue") +
  xlab(expression(paste(beta, "1 Variance"))) +
  ylab(expression(paste(Delta,"BIC"))) +
  scale_color_manual(values = "royalblue") +
  my_theme

# Plot delta BIC as function of slope noise with error bars - Polynomial
p5_poly = ggplot(sum_results_slope, aes(x = slope_noise)) +
  geom_point(aes(y = meanDeltaBICPoly)) +
  geom_line(aes(y = meanDeltaBICPoly)) +
  geom_errorbar(aes(ymin = meanDeltaBICPoly - sdDeltaBICPoly/sqrt(nrow(simulations_results)/nrow(sum_results_slope)),
                    ymax = meanDeltaBICPoly + sdDeltaBICPoly/sqrt(nrow(simulations_results)/nrow(sum_results_slope))),
                width = 0.02, color = "royalblue") +
  xlab(expression(paste(beta, "1 Variance"))) +
  ylab(expression(paste(Delta,"BIC"))) +
  scale_color_manual(values = "royalblue") +
  my_theme

sum_results_both = ddply(simulations_results,
                   c('slope_noise','shift_noise'),
                   summarise,
                   meanDeltaBIC = mean(delta_BIC, na.rm = TRUE),
                   sdDeltaBIC = sd(delta_BIC, na.rm = TRUE),
                   meanDeltaBICPoly = mean(delta_BIC_poly, na.rm = TRUE),
                   sdDeltaBICPoly = sd(delta_BIC_poly, na.rm = TRUE))
# Plot heatmap of delta BIC as a function of slope and shift noise - Linear
p6_linear = ggplot(sum_results_both, aes(x = slope_noise, y = shift_noise)) +
  geom_tile(aes(fill = meanDeltaBIC)) +
  scale_fill_viridis_c(name = "ΔBIC") +
  xlab(expression(paste(beta, "1 Variance"))) +
  ylab(expression(paste(gamma, " Variance"))) +
  my_theme

# Plot heatmap of delta BIC as a function of slope and shift noise - Polynomial
p6_poly = ggplot(sum_results_both, aes(x = slope_noise, y = shift_noise)) +
  geom_tile(aes(fill = meanDeltaBICPoly)) +
  scale_fill_viridis_c(name = "ΔBIC") +
  xlab(expression(paste(beta, "1 Variance"))) +
  ylab(expression(paste(gamma, " Variance"))) +
  my_theme
# Combine polynomial plots with title
poly_combined = (p4_poly + p6_poly) +
  plot_annotation(
    title = "Polynomial model on full category level continuum",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 14))
  )

# Combine linear plots with title
linear_combined = (p4_linear + p6_linear) +
  plot_annotation(
    title = "Linear model on ambiguity level (folded spectrum)",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 14))
  )

# Combine both sets with main title
final_plot = (linear_combined / poly_combined)
final_plot
ggsave("Figure2_0708.png", final_plot, width = 12, height = 10, dpi = 300)


slope_coef_ground_truth = mean(simulations_results$slope_coef_not_shifted[
  simulations_results$slope_noise == 0 & simulations_results$shift_noise == 0
])
poly_coef_1_ground_truth = mean(simulations_results$slope_coef_not_shifted[
  simulations_results$slope_noise == 0 & simulations_results$shift_noise == 0
])
poly_coef_2_ground_truth = mean(simulations_results$slope_coef_not_shifted[
  simulations_results$slope_noise == 0 & simulations_results$shift_noise == 0
])

str(simulations_results)

noisy_simulations = simulations_results[!(simulations_results$slope_noise == 0 | simulations_results$shift_noise == 0),]
nrow(noisy_simulations)
# Slope term in linear model
var(noisy_simulations$slope_coef_shifted,na.rm = TRUE)
var(noisy_simulations$slope_coef_not_shifted,na.rm = TRUE)

# Quadratic term in polynomial model
var(noisy_simulations$coef_2_poly_shifted,na.rm = TRUE)
var(noisy_simulations$coef_2_poly_not_shifted,na.rm = TRUE)

mean(noisy_simulations$slope_coef_not_shifted,na.rm = TRUE)


