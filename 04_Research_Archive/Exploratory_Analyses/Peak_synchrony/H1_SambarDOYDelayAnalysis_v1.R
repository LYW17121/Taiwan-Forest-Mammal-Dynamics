library(readr)
Sambar_IRG <- read_csv("R_IRG/Sambar_CTs_test/Sambar_IRG_full_table_altitude.csv")
View(Sambar_IRG)
Sambar_IRG$IRG_Peak_DOY <- round(Sambar_IRG$xmidS * 365)
Sambar_IRG$DOY_difference <- Sambar_IRG$RAI_Peak_DOY - Sambar_IRG$IRG_Peak_DOY
summary(Sambar_IRG$DOY_difference)
hist(Sambar_IRG$DOY_difference, breaks = 20, main = "Difference Between RAI Peak and IRG Peak",
     xlab = "RAI_DOY - IRG_DOY", col = "lightblue")
t.test(Sambar_IRG$DOY_difference)
# 或者非參數檢定：
wilcox.test(Sambar_IRG$DOY_difference, mu = 0)
plot(Sambar_IRG$altitude, Sambar_IRG$DOY_difference,
     xlab = "Altitude (m)", ylab = "ΔDOY (RAI - IRG)", main = "Altitude vs. Peak Offset")
abline(lm(DOY_difference ~ altitude, data = Sambar_IRG), col = "red")
