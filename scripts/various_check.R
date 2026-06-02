# dist has to be imported as dist <- c(
# +     197.9040746,196.8853363,199.9456661,202.1035952,202.26022,
# +     199.9017124,201.4167092,211.0947953,225.7259326,231.5696586,
# +     227.1584316,219.6451696,216.9414192,217.5110237,214.4775584,
# +     207.0003102,200.1904488,198.6413569,203.2653287,211.3872821,
# +     219.6088303,223.0468021,224.88745,233.3431611,240.1769219,
# +     243.3604855,234.93614)


mean(dist)
sd(dist)

group1 <- dist[1:5]
group2 <- dist[6:length(dist)]

mean(group1); sd(group1)
mean(group2); sd(group2)

t.test(group1, group2)

plot(dist, type="l", lwd=2,
     xlab="Profile (Y position)",
     ylab="Peak distance (nm)")
abline(h=mean(dist), col="red", lty=2)


install.packages("changepoint")
library(changepoint)

cp <- cpt.meanvar(dist, method="PELT")
plot(cp)
cpts(cp)


library(zoo)

roll_mean <- rollmean(dist, k=10, fill=NA)
plot(dist, type="l")
lines(roll_mean, col="red", lwd=3)


mean_wt <- mean(dist)
sd_wt   <- sd(dist)

hist(dist, breaks=20, main="WT SC lateral element distance",
     xlab="Distance (nm)")
abline(v=mean_wt, col="red", lwd=2)
abline(v=mean_wt - 2*sd_wt, col="blue", lty=2)



