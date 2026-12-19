# Estimate Kaplan–Meier curves and a Cox regression with censoring.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/time_to_event.R
# Requires: survival.

set.seed(1729)
out <- "atlas_time_to_event"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

library(survival)
group <- factor(rep(c("A","B"),each=100))
event <- rexp(length(group),rate=ifelse(group=="B",.06,.15))
censor <- runif(length(group),3,24)
dat <- data.frame(group,time=pmin(event,censor),status=as.integer(event<=censor))
save_table(dat,"observations")
km <- survfit(Surv(time,status)~group,data=dat)
fit <- coxph(Surv(time,status)~group,data=dat)
stopifnot(any(dat$status==0),any(dat$status==1),is.finite(coef(fit)))
save_table(data.frame(term=names(coef(fit)),summary(fit)$conf.int),"hazard_ratios")
save_table(data.frame(term=rownames(cox.zph(fit)$table),cox.zph(fit)$table),"ph_diagnostics")
pdf(file.path(out,"survival.pdf"))
plot(km,col=c("#005c71","#bd491b"),lwd=2,mark.time=TRUE,xlab="Time",ylab="Survival probability")
legend("topright",levels(group),col=c("#005c71","#bd491b"),lwd=2)
dev.off()
print(summary(fit)$conf.int)

