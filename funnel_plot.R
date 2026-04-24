# install.packages("metafor")
library(metafor)
dat<- read.csv("ligno_yeast.csv")
# yi = observed effect (here the study mean), vi = variance
res <- rma(yi = dat$Mean, vi = dat$SE, method = "REML", slab = dat$Study)

summary(res)
png("funnel.png", width = 3000, height = 2000, res = 300)
# Classic funnel plot (y = SE, inverted)
funnel(res,
       xlab = "Study mean (effect)",
       ylab = "Standard Error",
       main = "Funnel plot")
dev.off()
# Add vertical line at pooled estimate
abline(v = res$b, lty = 2)

# Egger's regression test for small-study effects (regression of standard normal deviate on SE)
regtest(res, model = "rma")   # p-value indicates asymmetry (small-study effects)

