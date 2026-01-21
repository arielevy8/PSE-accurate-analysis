library(plyr)
library(lme4)
library(lmerTest)
library(ggplot2)
library(simr)
library(merDeriv)
library(glmmTMB)
library(brms)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
d = read.csv('Krosch2022_data/Study1_long.csv')
d = d[d$Race == "White",] # Following Krosch, we only analyze white-identified participants
#preprocessing -----------
# remove subjects with more than 50% real mistakes, as stated in the paper
#mark Ss with real mistakes (i.e., categorized 100% latin as white and vice versa)
agg_data_pre_mis = ddply(d,c("ResponseId","Latino"),
                         summarize,
                         ans_white = sum(Choice == 0),
                         ans_latin = sum (Choice == 1))
agg_data_pre_mis$p = agg_data_pre_mis$ans_latin/(agg_data_pre_mis$ans_white+agg_data_pre_mis$ans_latin)
agg_data_pre_mis$q = 1-agg_data_pre_mis$p
responses = unique(d$ResponseId)
for (i in c(1:length(unique(agg_data_pre_mis$ResponseId)))){
  subset = agg_data_pre_mis[agg_data_pre_mis$ResponseId == responses[i],] # subset only obvious images
  real_mistakes = subset$p[subset$Latino == 0]+subset$q[subset$Latino == 100]
  agg_data_pre_mis$real_mistakes[agg_data_pre_mis$ResponseId == responses[i]] = real_mistakes
}

mistakes = aggregate(agg_data_pre_mis$real_mistakes,by = list(agg_data_pre_mis$ResponseId), FUN = mean)
hist(mistakes$x,main = 'real mistakes',xlab = 'mistakes')
nrow(mistakes[mistakes$x > 0.2,])
bad_sub_mis = unique(agg_data_pre_mis$ResponseId[agg_data_pre_mis$real_mistakes > 0.7])


#mark Ss with extreme RT:
#aggeragate by subject
agg_data_pre_RT = ddply(d,c("ResponseId"),
                        summarize,
                        RT = mean(Time, na.rm = T))

agg_data_pre_RT$zscore = abs(scale(agg_data_pre_RT$RT)) # calculate absolute value of z-score 

#mark Ss with extreme rt
bad_sub_rt = agg_data_pre_RT$ResponseId[agg_data_pre_RT$zscore > 3]

#remove bad Ss from the data:
d = d[!(d$ResponseId %in% bad_sub_mis),]
d = d[!(d$ResponseId %in% bad_sub_rt),]

#remove trials with extreme RT
d$abs_rt_zscore = abs(ave(d$Time,by = d$ResponseId, FUN = scale))
d = d[d$abs_rt_zscore < 3,]

# Create variables for mixed model comparison
d$morph_level = d$Latino
d$objective_ambiguity = abs(d$morph_level-50)
d$shifted_morph = d$morph_level-(d$PSE-50)
d$subjective_ambiguity = abs(d$shifted_morph-50)

ggplot(d, aes (x = objective_ambiguity, y = Time))+
  geom_smooth(method = lm, formula = y~x)+
  xlab('ambiguity level')+
  ylab('Response Time  (ms)')

ggplot(d, aes (x = subjective_ambiguity, y = Time))+
  geom_smooth(method = lm, formula = y~x)+
  xlab('Shifted ambiguity level')+
  ylab('Response Time  (ms)')

#Rescale 'time' variable before fitting models for interpetable output:
d$Time = d$Time/1000

#Fit inverse Gaussian model:
inv_model_not_shifted = glmer(Time ~ objective_ambiguity + (1|ResponseId),
                      data = d,
                      family = inverse.gaussian(link = "log"))
summary(inv_model_not_shifted)
BIC(inv_model_not_shifted)
# Residuals plot vs fitted:
plot(residuals(inv_model_not_shifted) ~ fitted(inv_model_not_shifted))

# Fit inverse Gaussian model shifted:
inv_model_shifted = glmer(Time ~ subjective_ambiguity + (1|ResponseId),
                      data = d,
                      family = inverse.gaussian(link = "log"))
summary(inv_model_shifted)
BIC(inv_model_shifted)

# Residuals plot vs fitted:
plot(residuals(inv_model_shifted) ~ fitted(inv_model_shifted))
# Compare BICs:
BIC(inv_model_not_shifted)-BIC(inv_model_shifted)

#Fit polynomial model:
poly_model = glmer(Time ~ poly(morph_level,2) + (1|ResponseId),
                  data = d,
                  family = inverse.gaussian(link = "log"))
summary(poly_model)
BIC(poly_model)
# QQ plot:
#Fit polynomial model shifted:
poly_model_shifted = glmer(Time ~ poly(shifted_morph,2) + (1|ResponseId),
                  data = d,
                  family = inverse.gaussian(link = "log"))
summary(poly_model_shifted)
BIC(poly_model_shifted)

# Compare BICs:
BIC(poly_model)-BIC(poly_model_shifted)


# Run all combinations of PSE estimation (2 links x 4 approaches) and summarize model BIC improvements in a table
# Define all estimation approaches and links
all_approaches <- c("mle", "hier_glmer", "bayes", "hier_bayes")
all_links <- c("logit", "probit")
# Prepare output dataframe
results <- data.frame(
  `Fitted sigmoid` = character(),
  `Estimation approach` = character(),
  `ΔBIC linear` = numeric(),
  `ΔBIC polynomial` = numeric(),
  stringsAsFactors = FALSE
)
source("find_PSE_flexible.R")
for(link in all_links) {
  for(approach in all_approaches) {
    # Label for APA-style table
    sigmoid_label <- ifelse(link == "logit", "Logistic", "Cumulative normal")
    app_label <- switch(
      approach,
      mle = "Maximum likelihood",
      hier_glmer = "Hierarchical GLM",
      bayes = "Bayesian",
      hier_bayes = "Hierarchical Bayesian"
    )

    # Estimate PSEs for this combination
    PSE_df <- find_PSE_flexible(d[, c("morph_level","Choice","ResponseId")],
                                link = link, approach = approach)
    colnames(PSE_df)[colnames(PSE_df) == "PSE"] <- "PSE_temp"
    d_temp <- merge(d, PSE_df, by = "ResponseId", all = FALSE)
    d_temp$shifted_morph_temp = d_temp$morph_level - (d_temp$PSE_temp - 50)
    d_temp$subjective_ambiguity_temp = abs(d_temp$shifted_morph_temp - 50)
    # Linear (ambiguity) model
    mod_linear = glmer(Time ~ subjective_ambiguity_temp + (1|ResponseId),
                       data = d_temp,
                       family = inverse.gaussian(link = "log"))
    # Polynomial (shifted-morph, 2nd order) model
    mod_poly = glmer(Time ~ poly(shifted_morph_temp, 2) + (1|ResponseId),
                     data = d_temp,
                     family = inverse.gaussian(link = "log"))

    # Delta BICs (relative to unshifted baseline)
    delta_bic_linear = BIC(inv_model_not_shifted) - BIC(mod_linear)
    delta_bic_poly = BIC(poly_model) - BIC(mod_poly)

    results <- rbind(
      results,
      data.frame(
        `Fitted sigmoid` = sigmoid_label,
        `Estimation approach` = app_label,
        `ΔBIC linear` = round(delta_bic_linear,2),
        `ΔBIC polynomial` = round(delta_bic_poly,2),
        stringsAsFactors = FALSE
      )
    )
  }
}

# Print as a nice APA-style table
cat("\nAPA-formatted Table: Improvements in BIC for Different PSE Fitting Methods\n")
library(knitr)
kable(results, align = "llcc", digits = 2,
      col.names = c("Fitted sigmoid", "Estimation approach", "$\\Delta$BIC linear", "$\\Delta$BIC polynomial"),
      caption = "Improvement in BIC (relative to unshifted models) for each fitting method."
)
# Generate an APA-style Word-pastable table
library(xtable)
apa_tab <- xtable(results,
                  align = c("l", "l", "l", "c", "c"),
                  digits = c(0, 0, 0, 2, 2),
                  caption = "Improvement in BIC (relative to unshifted models) for each fitting method.")
html_file <- "BIC_Improvement_Table_Krosch.html"
print(apa_tab, type = "html", file = html_file)
cat(paste0("HTML table saved to: ", html_file, "\n"))
