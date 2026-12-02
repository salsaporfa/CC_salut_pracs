air <- airquality[, c("Ozone", "Wind", "Temp", "Month")]
names(air) <- tolower(names(air))

air$ozone <- air$ozone * 1.96 

air$wind <- air$wind * 1.60934

air$temp <- (air$temp - 32) * 5 / 9

air$month <- factor(air$month, labels = month.abb[min(air$month):max(air$month)])

dim(air)
head(air, 5)
100 * mean(complete.cases(air))

summary(air)
### percentage of days exceeding 100 microg/m3 in ozone:
100 * mean(air$ozone > 100, na.rm = TRUE)

library(psych)

par(las = 1)
#plot(air, pch = 16, cex = 0.8, col = "firebrick")
psych::pairs.panels(air,
                    ci = TRUE,
                    ellipses = FALSE,
                    hist.col = "firebrick",
                    cex.labels = 2.5,
                    cex.axis = 1.5,
                    line.col = "blue", 
                    ci.col = "darkslategray1",
                    cex = 1.2,
                    cex.cor = 0.7)

### dummy empty plot:
# Store current par settings to restore later
old_par <- par(no.readonly = TRUE)

# Set all margins (mar) and outer margins (oma) to zero
par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0))

# Create the plot
plot(1, type = "n", axes = FALSE, xlab = "", ylab = "")

# Restore the original graphical parameters
par(old_par)









library(tlm)
data(cotinine)
head(cotinine, 3)
summary(cotinine)

par(las = 1,
    mfrow = c(1, 2),
    oma = c(0, 0, 0, 0),
    mgp = c(1.5, 0.5, 0),
    mar = c(2.7, 4, 0, 3) + 0.1,
    cex.axis = 0.8,
    cex.lab = 0.8,
    cex.main = 1)
plot(cotinine$cotinine, cotinine$weight, cex = 0.5, col = "darkgreen",
     xlab = "Cord serum cotinine level (ng/ml)",
     ylab = "")
mtext("Birth weight (g)", side = 2, line = 2.5, las = 0, cex = 0.9)

plot(cotinine$cotinine, cotinine$weight, log = "x", cex = 0.5, col = "darkgreen",
     xlab = "Cord serum cotinine level (ng/ml) (log scale)",
     ylab = "")
mtext("Birth weight (g)", side = 2, line = 2.5, las = 0, cex = 0.9)

########
modcot <- lm(weight ~ logcotinine, data = cotinine)
abline(modcot, col = "red", lwd = 3)


### quantiles of cotinine:
q1q3cot <- as.numeric(quantile(cotinine$cotinine, probs = c(1, 3) / 4))
q1cot <- q1q3cot[1]
q3cot <- q1q3cot[2]
qcot <- q3cot / q1cot

arrows(x0 = q1cot, y0 = 1700, x1 = q3cot, y1 = 1700,
       length = 0.1, lwd = 1.5, col = "blue")
text(sqrt(prod(q1q3cot)), 1900, expression(phantom(0)%*%(italic(q) == 12.1)), cex = 0.7, col = "blue")
#text(sqrt(50 * 500), 4500, expression(hat(beta) == plain(-80.0~g)), col = "orange")

text(sqrt(50 * 500), 4500,
     bquote(hat(beta) == .(sprintf("%.1f", coef(modcot)[2])) ~ "g"),
     col = "red")

library(tlm)
modcot <- tlm(weight ~ logcotinine, data = cotinine, xpow = 0)
modcot

summary(modcot)

# par(las = 1, mfrow = c(1, 2))
# # Fitted model in the original space:
# plot(modcot, xname = "Cotinine (ng/ml)", yname = "birth weight (g)", type = "original", observed = TRUE)
# 
# # Fitted model in the transformed space (and adding the observations):
# plot(modcot, xname = "Cotinine (ng/ml)", yname = "birth weight (g)", type = "transformed", observed = TRUE)



# par(las = 1, oma = c(0, 0, 0, 0), mgp = c(2, 1, 0), mar = c(3, 4, 3, 2.7) + 0.1, cex.axis = 0.8, cex.lab = 1, cex.main = 1)
# plot(modcot, type = "diagnosis")



MY(modcot, npoints = 12, space = "original", level = 0.95)

effectInfo(modcot)

effect(modcot)

### check q:
Q1 <- as.numeric(quantile(cotinine$cotinine, probs = 0.25))
Q3 <- as.numeric(quantile(cotinine$cotinine, probs = 0.75))
q <- Q3 / Q1
r <- 100 * (q - 1)
c(Q1 = Q1, Q3 = Q3, q = q, r = r)

p5p95 <- quantile(cotinine$cotinine, probs = c(5, 95) / 100)
np <- 5 
effect(modcot, x1 = p5p95[1], npoints = np, c = diff(p5p95) / (np - 1))





library(tlm)
data(imt)
head(imt, 3)
summary(imt)

par(las = 1,
    mfrow = c(1, 2),
    oma = c(0, 0, 0, 0),
    mgp = c(1.5, 0.5, 0),  #  c(2, 1, 0)
    mar = c(2.7, 4, 0, 3) + 0.1,  # c(3, 4, 1, 4) + 0.1,
    cex.axis = 0.8,
    cex.lab = 0.8, # 1
    cex.main = 1)
plot(imt$age, imt$imt, cex = 0.5, col = "darkgreen",
     xlab = "Age (year)",
     ylab = "")
mtext("IMT (mm)", side = 2, line = 3, las = 0)

plot(imt$age, imt$logimt, yaxt = "n", cex = 0.5, col = "darkgreen",
     xlab = "Age (year)",
     ylab = "")
aty <- seq(0.4, 1.6, by = 0.2)
axis(2, at = log(aty), labels = aty)
mtext("IMT (mm) (log scale)", side = 2, line = 3, las = 0)

########
modimt <- lm(logimt ~ age, data = imt)
abline(modimt, col = "red", lwd = 3)

### quantiles of age:
q1q3age <- as.numeric(quantile(imt$age, probs = c(1, 3) / 4))
q1age <- q1q3age[1]
q3age <- q1q3age[2]
cage <- diff(q1q3age)

arrows(x0 = q1age, y0 = log(1.4), x1 = q3age, y1 = log(1.4),
       length = 0.05, lwd = 1.5, col = "blue")
text(mean(q1q3age), log(1.5),
     bquote(+(italic(c) == .(cage) ~ "years")),
     cex = 0.7, col = "blue")
text(74, log(0.4), cex = 0.8,
     bquote(hat(beta) == .(sprintf("%.4f", coef(modimt)[2])) ~ "year"^-1),
     col = "red")

library(tlm)
modimt <- tlm(logimt ~ age, data = imt, ypow = 0)
modimt

summary(modimt)



par(las = 1, mfrow = c(1, 2))
# Fitted model in the original space:
plot(modimt, xname = "Age (year)", yname = "IMT (mm)", type = "original", observed = TRUE)

# Fitted model in the transformed space (and adding the observations):
plot(modimt, xname = "Age (year)", yname = "IMT (mm)", type = "transformed", observed = TRUE)

# par(las = 1, oma = c(0, 0, 0, 0), mgp = c(2, 1, 0), mar = c(3, 4, 3, 2.7) + 0.1, cex.axis = 0.8, cex.lab = 1, cex.main = 1)
# plot(modimt, type = "diagnosis")



MY(modimt, npoints = 10, space = "original", level = 0.95)

effectInfo(modimt)

effect(modimt)

### check c:
q1q3age <- as.numeric(quantile(imt$age, probs = c(1, 3) / 4))
cage <- diff(q1q3age)
c(Q1 = q1q3age[1], Q3 = q1q3age[2], c = cage)

p10p90 <- as.numeric(quantile(imt$age, probs = c(1, 9) / 10))
np <- 4
effect(modimt, x1 = p10p90[1], npoints = np, c = diff(p10p90) / np)





library(tlm)
data(feld1)
head(feld1, 2)
summary(feld1)

par(las = 1,
    mfrow = c(1, 2),
    oma = c(0, 0, 0, 0),
    mgp = c(1.5, 0.5, 0),
    mar = c(2.7, 4, 0, 3) + 0.1,
    cex.axis = 0.8,
    cex.lab = 0.8,
    cex.main = 1)

### define colors and points style:
catnum <- as.numeric(feld1$cat)
catcolor <- c("forestgreen", "orange")
catcolorvector <- catcolor[catnum]
catpch <- c(1, 3)
catpchvector <- catpch[catnum]

### plot in natural scale:
plot(x = feld1$mattress, y = feld1$room,
     cex = 0.5,
     col = catcolorvector,
     pch = catpchvector,
     xlab = expression("Mattress level ("*mu*"g/g)"),
     ylab = "")
mtext(text = expression("Room level ("*mu*"g/g)"),
      side = 2,
      line = 2.5,
      las = 0,
      cex = 0.8)
legend("bottomright",
       title = "Cat:",
       legend = levels(feld1$cat), 
       col = catcolor,
       pch = catpch,
       cex = 0.6)

### plot in log-log scale:
plot(feld1$logmattress, feld1$logroom,
     xaxt = "n",
     yaxt = "n",
     cex = 0.5,
     col = catcolorvector,
     pch = catpchvector,
     xlab = expression("Mattress level ("*mu*"g/g) (log scale)"),
     ylab = "")
atx <- c(1, 100 * (1:4))
axis(1, at = log(atx), labels = atx)
aty <- c(1, 500 * (1:4))
axis(2, at = log(aty), labels = aty)
mtext(text = expression("Room level ("*mu*"g/g)"),
      side = 2,
      line = 1.7,
      las = 0,
      cex = 0.8)
mtext(text = "(log scale)",
      side = 2,
      line = 1.2,
      las = 0,
      cex = 0.8)

### BEGIN add fitted model lines
modcat <- lm(logroom ~ logmattress + cat, data = feld1)

# model betas:
bcat_0 <- coef(modcat)[1]
bcat_logmattress <- coef(modcat)[2]
bcat_catyes <- coef(modcat)[3]

# auxiliary sequence of X values:
logmattressaux <- seq(from = min(feld1$logmattress),
                      to = max(feld1$logmattress),
                      length.out = 100)

# Y values for cat = "no":
logroomaux_catno <- bcat_0 + bcat_logmattress * logmattressaux

# Y values for cat = "yes":
logroomaux_catyes <- logroomaux_catno + bcat_catyes

# cat = no:
lines(x = logmattressaux, y = logroomaux_catno,
      col = catcolor[1], lwd = 2)

# cat = yes:
lines(x = logmattressaux,
      y = logroomaux_catyes,
      col = catcolor[2],
      lwd = 2)
### END add model lines


### quantiles of mattress allergen levels:
q1q3mat <- as.numeric(quantile(feld1$mattress, probs = c(1, 3) / 4))
q1mat <- q1q3mat[1]
q3mat <- q1q3mat[2]
qmat <- q3mat / q1mat

aty <- log(0.006) # log(0.004)
arrows(x0 = log(q1mat),
       y0 = aty,
       x1 = log(q3mat),
       y1 = aty,
       length = 0.05,
       lwd = 1.5,
       col = "blue")
text(x = 0.55 * log(prod(q1q3mat)),
     y = 1.15 * aty,
     bquote(x(italic(q) == .(sprintf("%.1f", qmat)))),
     cex = 0.6,
     col = "blue")
text(x = log(0.05),
     y = log(1200),
     cex = 0.8,
     bquote(hat(beta) == .(sprintf("%.4f", coef(modcat)[2]))),
     col = "red")

library(tlm)
modcat <- tlm(logroom ~ logmattress + cat, data = feld1, ypow = 0, xpow = 0)
modcat

summary(modcat)

# par(las = 1, mfrow = c(1, 2))
# # Fitted model in the original space:
# plot(modcat, type = "original", xname = "Mattress level (microg/g)", yname = "room level (microg/g)")
# 
# # Fitted model in the transformed space (and adding the observations):
# plot(modcat, type = "transformed", observed = TRUE, xname = "Mattress level", yname = "room level")



# par(las = 1, oma = c(0, 0, 0, 0), mgp = c(2, 1, 0), mar = c(3, 4, 3, 2.7) + 0.1, cex.axis = 0.8, cex.lab = 1, cex.main = 1)
# plot(modcat, type = "diagnosis")



MY(modcat, npoints = 6, space = "original", level = 0.95)

effectInfo(modcat)

effect(modcat)

### check q and r:
q1q3mat <- as.numeric(quantile(feld1$mattress, probs = c(1, 3) / 4))
q <- q1q3mat[2] / q1q3mat[1]
r <- 100 * (q - 1)
c(Q1 = q1q3mat[1], Q3 = q1q3mat[2], q = q, r = r)

p5p95mat <- quantile(feld1$mattress, probs = c(5, 95) / 100)
np <- 4
effect(modcat, x1 = p5p95mat[1], npoints = np, c = diff(p5p95mat) / (np - 1))



data(glucose)  # library(tlm)
summary(glucose)

par(las = 1,
    mfrow = c(1, 2),
    oma = c(0, 0, 0, 0),
    mgp = c(1.5, 0.5, 0),
    mar = c(2.7, 4, 0, 3) + 0.1,
    cex.axis = 0.8,
    cex.lab = 0.8,
    cex.main = 1)
# par(las = 1, mfrow = c(1, 2), oma = c(0, 0, 0, 0), mgp = c(2, 1, 0), mar = c(3, 4, 1, 4) + 0.1, cex.axis = 0.8, cex.lab = 1, cex.main = 1)
plot(x = glucose$trigly,
     y = glucose$gluco,
     cex = 0.5,
     col = "blue",
     xlab = "Triglycerides (mg/dl)",
     ylab = "")
mtext(text = "Glucose (mg/dl)",
      side = 2,
      line = 2,
      las = 0)

################################
################################

plot(x = glucose$inv12tri,
     y = glucose$inv2glu,
     cex = 0.5,
     col = "blue",
     xlab = expression("Triglycerides"^{-1/2}),
     ylab = "")
mtext(text = expression("Glucose"^{-2}),
      side = 2,
      line = 3.5,
      las = 0)

########
modgluco <- lm(inv2glu ~ inv12tri, data = glucose)
abline(modgluco, col = "blue", lwd = 2)

text(x = 0.155,
     y = 0.00003,
     labels = bquote(hat(beta) == .(sprintf("%.5f", coef(modgluco)[2]))),
     cex = 0.8,
     col = "red")

library(tlm)
modglucose <- tlm(inv2glu ~ inv12tri, data = glucose, ypow = -2, xpow = -1/2)
modglucose

summary(modglucose)

# par(las = 1, mfrow = c(1, 2))
# # Fitted model in the original space:
# plot(modglucose, type = "original", xname = "Triglycerides (mg/dl)", yname = "glucose (mg/dl)")
# 
# # Fitted model in the transformed space (and adding the observations):
# plot(modglucose, type = "transformed", observed = TRUE, xname = "Triglycerides", yname = "glucose")



# par(las = 1, oma = c(0, 0, 0, 0), mgp = c(2, 1, 0), mar = c(3, 4, 3, 2.7) + 0.1, cex.axis = 0.8, cex.lab = 1, cex.main = 1)
# plot(modglucose,
#      type = "diagnosis")



MY(modglucose, npoints = 4, space = "original", level = 0.95)



effectInfo(modglucose)
