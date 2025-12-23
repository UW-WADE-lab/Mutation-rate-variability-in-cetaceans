#whole genome mutation rate linear models testing and graphs
#Sophie Garrote 
#4/18/2024
#Modfied by AVC 7/2024

## set up environment ----------------------------------------------------------
library(ltm)
library(modelsummary)
library(lme4)
library(lmerTest)
library(tidyverse)
library(ggplot2)
library(PNWColors)
library(ggnewscale)
library(corrplot)

library(ape)
library(geiger)
library(nlme)
library(phytools)
library(evomap)


#load mutation data 
load("whole_mutation_rate_df.Rdata") #from whole_genome_rate R script

#load metadata
genome_metadata <- read.csv("genome_metadata.csv")

pgls_species <- genome_metadata %>% 
  filter(abbrev != "Kbre") %>% 
  distinct(species_latin) %>% 
  pull(species_latin) 
  
#load cetacean phylogeny
cet_tree <- read.tree("cetacea_species.nwk")
cet_tree <- keep.tip(cet_tree, tip = pgls_species)

##CORRELATION TESTING-----------------------------------------------------------
# correlation matrix
demographic_variables <- species_mrate_gen %>% dplyr::select(c("gen_time","length_m","lifespan"))
demographic_correlation <- cor(demographic_variables, use = "complete.obs")
demographic_correlation

corrplot(demographic_correlation, method = "shade",type = "upper", 
         order = "hclust", addCoef.col = "black", diag = FALSE)
round(demographic_correlation[2,3], digits = 2)
#0.83
# correlation between infraorder and lifespan?
life_order_corr <- biserial.cor(species_mrate_gen$lifespan, species_mrate_gen$infraorder)
# 0.64

# Is mrate NORMALLY DISTRIBUTED?------------------------------------------------

# mrate histogram (only Kbre + McGowen)
hist(species_mrate_gen$rate)
shapiro.test(species_mrate_gen$rate)
# p-value = 0.95

# mrate histogram (all references + estimates)
hist(whole_mrate_data$rate)
shapiro.test(whole_mrate_data$rate)
# p-value = 2.2e-16

## Yes, mrate is normally distributed for the set of data being used in 
## modeling (only Kbre reference + McGowen estimate/whole_mrate_graph data frame)

##LIFESPAN + RATE MODELS--------------------------------------------------------

#Phylogenetic Generalized Least Squares (PGLS)

#mutations/year by lifespan
lifespan_pgls_year <- gls(rate ~ lifespan + gen_time + length_m, 
                          correlation = corBrownian(phy = cet_tree, form = ~species_latin),
                     data=species_mrate_year, method = "ML",
                     na.action=na.exclude)

summary(lifespan_pgls_year)

lifespan_year_tTable <- summary(lifespan_pgls_year)$tTable

#Plot by generation time

#lifespan and gen_time (supplement)
pred_grid <- expand.grid(lifespan = seq(10,150,5), gen_time = seq(10,40,1), length_m = mean(species_mrate_year$length_m))

predicted <- predict(lifespan_pgls_year, pred_grid, se.fit = TRUE) %>% as.data.frame() %>% bind_cols(pred_grid) %>% rename("rate" = 1)

mrate_gentime_lifespan_year_plot_supp <- ggplot() +
  theme_light() +
  geom_line(data = predicted, aes(x = gen_time, y = rate, color = as.factor(lifespan))) +
  coord_cartesian(xlim = c(10,40), ylim = c(4.5e-10,8e-10)) +
  labs(x="Generation time", y="Substitutions/site/year") +
  theme_light() +
  theme(text = element_text(size = 14)) +
  theme(plot.margin = unit(c(10,30,0,0), 'pt'), 
        axis.title.y = element_text(margin = margin(t=0,r=12,b=0,l=5)),
        axis.title.x = element_text(margin = margin(t=12,r=0,b=5,l=0))) +
  scale_color_manual(values=pnw_palette(n=31,name="Sunset"),
                     name = "Lifespan (yrs)", breaks = c("10", "150")) +
  new_scale_colour() +
  geom_point(data = species_mrate_year, aes(x = gen_time, y = rate, color = infraorder), size = 2) +
  scale_color_manual(values=pnw_palette(n=6,name="Cascades")[c(3,6)],
                     name = "")

#length and gen_time (supplement)
pred_grid_l <- expand.grid(lifespan = mean(species_mrate_year$lifespan), 
                           gen_time = seq(10,40,1), 
                           length_m = seq(round(min(species_mrate_year$length_m)),round(max(species_mrate_year$length_m)),1))

predicted_l <- predict(lifespan_pgls_year, pred_grid_l, se.fit = TRUE) %>% as.data.frame() %>% bind_cols(pred_grid_l) %>% rename("rate" = 1)

mrate_gentime_length_year_plot_supp <- ggplot() +
  theme_light() +
  geom_line(data = predicted_l, aes(x = gen_time, y = rate, color = as.factor(length_m))) +
  coord_cartesian(xlim = c(10,40), ylim = c(4.5e-10,8e-10)) +
  labs(x="Generation time", y="Substitutions/site/year") +
  theme_light() +
  theme(text = element_text(size = 14)) +
  theme(plot.margin = unit(c(10,30,0,0), 'pt'), 
        axis.title.y = element_text(margin = margin(t=0,r=12,b=0,l=5)),
        axis.title.x = element_text(margin = margin(t=12,r=0,b=5,l=0))) +
  scale_color_manual(values=pnw_palette(n=31,name="Sunset"),
                     name = "Length (m)", breaks = c(3,25)) +
  new_scale_colour() +
  geom_point(data = species_mrate_year, aes(x = gen_time, y = rate, color = infraorder), size = 2) +
  scale_color_manual(values=pnw_palette(n=6,name="Cascades")[c(3,6)],
                     name = "")

#gen_time only (main paper)

pGLS_ci_year<-gls.ci(species_mrate_year$rate,species_mrate_year$gen_time,vcv(cet_tree))

ci_year <- data.frame(x = pGLS_ci_year[["CI.plot"]][["X"]], 
                      ymin = pGLS_ci_year[["CI.plot"]][["Lower2.5"]],
                      ymax = pGLS_ci_year[["CI.plot"]][["Upper2.5"]])

mrate_gentime_year_plot <- ggplot(data = species_mrate_year) +
  geom_point(aes(x = gen_time, y = rate, color = infraorder), size = 3) +
  theme_light() +
  geom_abline(slope = coef(lifespan_pgls_year)[3],
              intercept = coef(lifespan_pgls_year)[1]) +
  geom_ribbon(data = ci_year, aes(x= x, ymin = ymin, 
                                  ymax = ymax), alpha = 0.4, fill = "grey50")+
  coord_cartesian(xlim = c(10,40), ylim = c(2.5e-10,9e-10)) +
  labs(x="Generation time", y="Substitutions/site/year") +
  theme_light() +
  theme(text = element_text(size = 14)) +
  theme(plot.margin = unit(c(10,30,0,0), 'pt'), 
        axis.title.y = element_text(margin = margin(t=0,r=12,b=0,l=5)),
        axis.title.x = element_text(margin = margin(t=12,r=0,b=5,l=0))) +
  scale_color_manual(values=pnw_palette(n=6,name="Cascades")[c(3,6)],
                     name = "")

mrate_gentime_year_plot

#Plot by maximum lifespan

# pGLS_ci_year_life<-gls.ci(species_mrate_year$rate,species_mrate_year$lifespan,vcv(cet_tree))
# 
# 
# ci_year_life <- data.frame(x = pGLS_ci_year_life[["CI.plot"]][["X"]], 
#                       ymin = pGLS_ci_year_life[["CI.plot"]][["Lower2.5"]],
#                       ymax = pGLS_ci_year_life[["CI.plot"]][["Upper2.5"]])

# mrate_lifespan_year_plot <- ggplot(data = species_mrate_year) +
#   geom_point(aes(x = lifespan, y = rate, color = infraorder), size = 3) +
#   theme_light() +
#   geom_abline(slope = coef(lifespan_pgls_year)[2],
#               intercept = coef(lifespan_pgls_year)[1]) +
#   geom_ribbon(data = ci_year_life, aes(x= x, ymin = ymin, 
#                                   ymax = ymax), alpha = 0.4, fill = "grey50")+
#   coord_cartesian(xlim = c(10,150), ylim = c(2.5e-10,9e-10)) +
#   labs(x="Lifespan", y="Substitutions/site/year") +
#   theme_light() +
#   theme(text = element_text(size = 14)) +
#   theme(plot.margin = unit(c(10,30,0,0), 'pt'), 
#         axis.title.y = element_text(margin = margin(t=0,r=12,b=0,l=5)),
#         axis.title.x = element_text(margin = margin(t=12,r=0,b=5,l=0))) +
#   scale_color_manual(values=pnw_palette(n=6,name="Cascades")[c(3,6)],
#                      name = "")

#AIC table
pgls_year_models <- data.frame(model = c("lifespan", "length (m)", "generation time",
                                         "all parameters"),
                               AIC = c(AIC(gls(rate ~ lifespan, 
                                               correlation = corBrownian(phy = cet_tree, form = ~species_latin),
                                               data=species_mrate_year, method = "ML",
                                               na.action=na.exclude)),
                                       AIC(gls(rate ~ length_m, 
                                               correlation = corBrownian(phy = cet_tree, form = ~species_latin),
                                               data=species_mrate_year, method = "ML",
                                               na.action=na.exclude)),
                                       AIC(gls(rate ~ gen_time, 
                                               correlation = corBrownian(phy = cet_tree, form = ~species_latin),
                                               data=species_mrate_year, method = "ML",
                                               na.action=na.exclude)),
                                       AIC(gls(rate ~ lifespan + length_m + gen_time, 
                                               correlation = corBrownian(phy = cet_tree, form = ~species_latin),
                                               data=species_mrate_year, method = "ML",
                                               na.action=na.exclude))))

#mutations/generation by lifespan
lifespan_pgls_gen <- gls(rate ~ lifespan, correlation = corBrownian(phy = cet_tree, form = ~species_latin),
                     data=species_mrate_gen, method = "REML",
                     na.action=na.exclude)

summary(lifespan_pgls_gen)
AIC(lifespan_pgls_gen)

lifesize_pgls_gen <- gls(rate ~ lifespan + length_m, correlation = corBrownian(phy = cet_tree, form = ~species_latin),
                         data=species_mrate_gen, method = "REML",
                         na.action=na.exclude)

summary(lifesize_pgls_gen)
AIC(lifesize_pgls_gen)

lifespan_tTable <- summary(lifespan_pgls_gen)$tTable

species_mrate_gen_noKog <- species_mrate_gen %>% 
  filter(abbrev != "Kbre")

pGLS_ci<-gls.ci(species_mrate_gen_noKog$rate,species_mrate_gen_noKog$lifespan,vcv(cet_tree))

par(mfrow=c(1,1))
plot(rate~lifespan, data = species_mrate_gen)
abline(lifespan_pgls_gen)
lines(pGLS_ci$CI.plot$X,pGLS_ci$CI.plot$Lower2.5,lty=2)
lines(pGLS_ci$CI.plot$X,pGLS_ci$CI.plot$Upper2.5,lty=2)

ci <- data.frame(x = pGLS_ci[["CI.plot"]][["X"]], 
                 ymin = pGLS_ci[["CI.plot"]][["Lower2.5"]],
                 ymax = pGLS_ci[["CI.plot"]][["Upper2.5"]])

mrate_life_lm_plot <- ggplot(data = species_mrate_gen) +
  geom_point(aes(x = lifespan, y = rate, color = infraorder), size = 3) +
  theme_light() +
  geom_abline(slope = coef(lifespan_pgls_gen)[2],
              intercept = coef(lifespan_pgls_gen)[1]) +
  geom_ribbon(data = ci, aes(x= x, ymin = ymin, 
                             ymax = ymax), alpha = 0.4, fill = "grey50")+
  coord_cartesian(xlim = c(20,140), ylim = c(0,2.5e-8)) +
  labs(x="Maximum lifespan", y="Subsitutions/site/gen") +
  theme_light() +
  theme(text = element_text(size = 14)) +
  theme(plot.margin = unit(c(10,30,0,0), 'pt'), 
        axis.title.y = element_text(margin = margin(t=0,r=12,b=0,l=5)),
        axis.title.x = element_text(margin = margin(t=12,r=0,b=5,l=0))) +
  scale_color_manual(values=pnw_palette(n=6,name="Cascades")[c(3,6)],
                     name = "")

## LINEAR model and plot -------------------------------------------------------
#lifespan
lifespan_lm <- lm(formula = rate ~ lifespan, data=species_mrate_year)
summary(lifespan_lm)

plot(lifespan_lm$fitted, lifespan_lm$residuals)

#generation time
generation_lm <- lm(formula = rate ~ gen_time, data=species_mrate_year)
summary(generation_lm)

plot(generation_lm$fitted, generation_lm$residuals)

#lifespan + generation_time
lifegen_lm <- lm(formula = rate ~ lifespan + gen_time, data = species_mrate_year)
summary(lifegen_lm)

##save dataframes---------------------------------------------------------------
save(life_order_corr, lifespan_pgls_gen, lifesize_pgls_gen, lifespan_year_tTable, ci, 
     lifespan_tTable, demographic_correlation, mrate_gentime_year_plot,
     mrate_life_lm_plot, pgls_year_models, mrate_gentime_lifespan_year_plot_supp,
     mrate_gentime_length_year_plot_supp,
     file = "mrate_models_df.Rdata")
