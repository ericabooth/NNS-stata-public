# r_fidelity.R
# Compares nnsreg with the function NNS.reg() of the R package NNS (Viole),
# version 14.3.1, on the motorcycle data.
#
# Input:  examples/moto_for_r.csv, written by motorcycle_example.do, with the
#         columns time, accel, connect_fit, and ols_fit.  The last two are the
#         fitted values of nnsreg at its default order, 4, with
#         method(connect) and method(ols).
# Output: examples/output/r_fidelity.csv
#
# With one regressor, NNS.reg() splits the data on the regressor alone, as
# nnsreg does by default.  When it is given the same order and
# noise.reduction = "mean", its regression points are the group means that
# nnsreg uses, and the two fits differ only near the ends, where the programs
# follow different rules.  With its own defaults, NNS.reg() takes the order from
# the dependence between the variables and uses another center.
#
# Run it from the top folder of the repository: Rscript examples/r_fidelity.R

suppressMessages(library(NNS))

args <- commandArgs(trailingOnly = TRUE)
csv <- if (length(args) >= 1) args[1] else "examples/moto_for_r.csv"
out <- if (length(args) >= 2) args[2] else "examples/output/r_fidelity.csv"
d <- read.csv(csv)

# Group means at order 4: split every group of more than 8 observations at its
# mean, three times.
groups <- rep(1, nrow(d))
for (level in 2:4) {
    size <- ave(d$time, groups, FUN = length)
    center <- ave(d$time, groups, FUN = mean)
    groups <- ifelse(size > 8, 2 * groups + (d$time > center), 2 * groups)
}
means <- aggregate(cbind(time, accel) ~ groups, data = d, FUN = mean)
means <- means[order(means$time), ]

fit_r <- function(...) {
    f <- NNS.reg(d$time, d$accel, plot = FALSE, ...)
    points <- as.data.frame(f$regression.points)
    yhat <- approx(points$x, points$y, xout = d$time, ties = mean)$y
    list(points = points, yhat = yhat)
}
describe <- function(label, f) {
    data.frame(
        r_call = label,
        r_segments = nrow(f$points) - 1,
        rms_diff_connect = round(sqrt(mean((f$yhat - d$connect_fit)^2)), 2),
        cor_connect = round(cor(f$yhat, d$connect_fit), 4),
        cor_ols = round(cor(f$yhat, d$ols_fit), 4)
    )
}

same <- fit_r(order = 4, noise.reduction = "mean")
inner <- same$points[-c(1, nrow(same$points)), ]
stopifnot(nrow(inner) == nrow(means))
gap <- max(abs(inner$x - means$time), abs(inner$y - means$accel))
cat(sprintf("Largest difference between the inner points of NNS.reg() and the group means: %.1e\n\n", gap))
stopifnot(gap < 1e-6)

result <- rbind(
    describe('order = 4, noise.reduction = "mean"', same),
    describe("order = 4", fit_r(order = 4)),
    describe("defaults", fit_r())
)
print(result, row.names = FALSE)
write.csv(result, out, row.names = FALSE)
