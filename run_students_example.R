###############################################################################
###############################  Run simulation ###############################
###############################################################################
require("viridis")
source("student_example_functions.R")

col_pal = viridis(3, direction = -1)

## set seed for reproducibility
set.seed( 12442)

## MCMC simulation parameters 
maxmh = 1000000
nchain = 3
burnin = 2500

## set model parameters: T = 3, alpha = 10, beta = 20 and N = 50
alpha_val = 10
beta_val = 20
times = 3
trueN = 50
## covariate parameters
L = 2
prob_l = c(0.55, 0.45)

## generate observations from population
sim_pop = sim_pop_Mh(N=trueN, alpha = alpha_val, beta = beta_val, times, L = L, prob_l = prob_l)
x = sim_pop[[1]]
x = x[rowSums(x)>0, ]
n = nrow(x)
cat = sim_pop[[3]][rowSums(sim_pop[[1]])>0]

## generate initial values for each chain
A0 = list()
N0 = nrow(x) + extraDistr::rtpois(nchain, 20, 0)
x_omega = matrix(c(1, 1, 1, 
                   1, 1, 0, 
                   1, 0, 1, 
                   1, 0, 0, 
                   0, 1, 1, 
                   0, 1, 0, 
                   0, 0, 1, 
                   0, 0, 0), ncol = 3, byrow=T)
A_0 = list()
p_0 = list()
cat_0 = list()
for(ch in 1:nchain){
  temp_A = matrix(0, nrow = N0[ch], ncol = times)
  temp_A[1:n, 1:times] = x
  p_0[[ch]] = rbeta(N0[[ch]], alpha_val, beta_val)
  cat_0[[ch]] = c(cat, sample(1:L, N0[ch]-n, replace=T))
  ## rearrange dataset by observations
  type_omega = vector("integer", N0[ch])
  for(ii in 1:N0[ch]){
    val = rep(1, nrow(x_omega))
    for(jj in 1:times){
      val= val*(temp_A[ii, jj] == x_omega[, jj])
    }
    type_omega[ii] = which(val==1)
  }
  map = matrix(0, nrow = N0[ch], ncol = 2)
  map[,1] = 1:N0[ch]
  map[,2] = sort(type_omega, index.return = T)$ix
  
  A_0[[ch]] = cbind(temp_A[map[,2],], p_0[[ch]])
  A_0[[ch]] = cbind(cat_0[[ch]][map[,2]], A_0[[ch]])
}

## create storage datasets for each chain and simulation
out1 = out2  = matrix(0, nrow = nchain*maxmh, ncol = 4)
counter1 = 1
for(ch in 1:nchain){
  out1[counter1, ] = out2[counter1, ] =
    c(N0[ch], ch, 1, counter1)  
  counter1 = counter1 + 1
}
counter2 = counter1b = counter2b = counter1c = counter2c = counter1
N_current1 = N_current2 = N0
data1 = data2 = A_0

out1b = out2b = out1c = out2c = out1 
data1b = data2b = data1c = data2c = data1
N_current1c = N_current2c = N_current1b = N_current2b = N_current1

label_est = TRUE

## run simulation
for(it in 2:maxmh){
  for(ch in 1:nchain){
    
    temp1 = RJ_tail_sampler(times=times, N = N_current1[ch], n=n, 
                            data = data1[[ch]], pi = prob_l, alpha = alpha_val, beta = beta_val, L=L, 
                            sampler = 1, combinatorial = 1, label_est = label_est)
    N_current1[ch] = temp1[[1]]
    data1[[ch]] = temp1[[2]]
    data1[[ch]] = update_p_i(N = N_current1[ch], x = data1[[ch]], alpha = alpha_val, beta = beta_val, times)
    
    temp2 = RJ_tail_sampler(times=times, N = N_current2[ch], n=n, 
                            data = data2[[ch]], pi = prob_l, alpha = alpha_val, beta = beta_val, L=L, 
                            sampler = 1, combinatorial = 0, label_est = label_est)
    N_current2[ch] = temp2[[1]]
    data2[[ch]] = temp2[[2]]
    data2[[ch]] = update_p_i(N = N_current2[ch], x = data2[[ch]], alpha = alpha_val, beta = beta_val, times)
    
    ## random sampler 
    temp1 = RJ_tail_sampler(times=times, N = N_current1b[ch], n=n, 
                            data = data1b[[ch]], pi = prob_l, alpha = alpha_val, beta = beta_val, L=L, 
                            sampler = 2, combinatorial = 1, label_est = label_est)
    N_current1b[ch] = temp1[[1]]
    data1b[[ch]] = temp1[[2]]
    data1b[[ch]] = update_p_i(N = N_current1b[ch], x = data1b[[ch]], alpha = alpha_val, beta = beta_val, times)
    
    temp2 = RJ_tail_sampler(times=times, N = N_current2b[ch], n=n, 
                            data = data2b[[ch]], pi = prob_l, alpha = alpha_val, beta = beta_val, L=L, 
                            sampler = 2, combinatorial = 0, label_est = label_est)
    N_current2b[ch] = temp2[[1]]
    data2b[[ch]] = temp2[[2]]
    data2b[[ch]] = update_p_i(N = N_current2b[ch], x = data2b[[ch]], alpha = alpha_val, beta = beta_val, times)
    
    ## N-n sampler
    temp1 = RJ_tail_sampler(times=times, N = N_current1c[ch], n=n, 
                            data = data1c[[ch]], pi = prob_l, alpha = alpha_val, beta = beta_val, L=L, 
                            sampler = 3, combinatorial = 1, label_est = label_est)
    N_current1c[ch] = temp1[[1]]
    data1c[[ch]] = temp1[[2]]
    data1c[[ch]] = update_p_i(N = N_current1c[ch], x = data1c[[ch]], alpha = alpha_val, beta = beta_val, times)
    
    temp2 = RJ_tail_sampler(times=times, N = N_current2c[ch], n=n, 
                            data = data2c[[ch]], pi = prob_l, alpha = alpha_val, beta = beta_val, L=L, 
                            sampler = 3, combinatorial = 0, label_est = label_est)
    N_current2c[ch] = temp2[[1]]
    data2c[[ch]] = temp2[[2]]
    data2c[[ch]] = update_p_i(N = N_current2c[ch], x = data2c[[ch]], alpha = alpha_val, beta = beta_val, times)
    
    if(label_est){
      data1[[ch]] = update_L(N = N_current1[ch], x = data1[[ch]], L = L, prob_l = prob_l, times = times)
      data2[[ch]] = update_L(N = N_current2[ch], x = data2[[ch]], L, prob_l, times)
      data1b[[ch]] = update_L(N = N_current1b[ch], x = data1b[[ch]], L, prob_l, times)
      data2b[[ch]] = update_L(N = N_current2b[ch], x = data2b[[ch]], L, prob_l, times)
      data1c[[ch]] = update_L(N = N_current1c[ch], x = data1c[[ch]], L, prob_l, times)
      data2c[[ch]] = update_L(N = N_current2c[ch], x = data2c[[ch]], L, prob_l, times)
      
    }
    
    out2c[counter2c, ] = c(N_current2c[ch], ch, it, counter2c)
    counter2c = counter2c + 1
    
    out1c[counter1c, ] = c(N_current1c[ch], ch, it, counter1c)
    counter1c = counter1c + 1
    
    out2b[counter2b, ] = c(N_current2b[ch], ch, it, counter2b)
    counter2b = counter2b + 1
    
    out1b[counter1b, ] = c(N_current1b[ch], ch, it, counter1b)
    counter1b = counter1b + 1
    
    out2[counter2, ] = c(N_current2[ch], ch, it, counter2)
    counter2 = counter2 + 1
    
    out1[counter1, ] = c(N_current1[ch], ch, it, counter1)
    counter1 = counter1 + 1
    
  }  
}

###############################################################################
###############################   Summaries     ###############################
###############################################################################
draws_combo1 = as.data.frame(out1[out1[,3]>burnin, ])
colnames(draws_combo1) = c("N", ".chain", ".iteration", ".draw")
draws_combo1 <- as_draws_df(draws_combo1)

draws_combo2 = as.data.frame(out2[out2[,3]>burnin, ])
colnames(draws_combo2) = c("N", ".chain", ".iteration", ".draw")
draws_combo2 <- as_draws_df(draws_combo2)

draws_combo1b = as.data.frame(out1b[out1b[,3]>burnin, ])
colnames(draws_combo1b) = c("N", ".chain", ".iteration", ".draw")
draws_combo1b <- as_draws_df(draws_combo1b)

draws_combo2b = as.data.frame(out2b[out2b[,3]>burnin, ])
colnames(draws_combo2b) = c("N", ".chain", ".iteration", ".draw")
draws_combo2b <- as_draws_df(draws_combo2b)

ess_vals = c()
ess_vals[1] = summarise_draws(draws_combo1, ess_bulk)$ess_bulk
ess_vals[2] = summarise_draws(draws_combo2, ess_bulk)$ess_bulk
ess_vals[3] = summarise_draws(draws_combo1b, ess_bulk)$ess_bulk
ess_vals[4] = summarise_draws(draws_combo2b, ess_bulk)$ess_bulk

sum1 = summarise_draws(draws_combo1, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum2 = summarise_draws(draws_combo2, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum3 = summarise_draws(draws_combo1b, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum4 = summarise_draws(draws_combo2b, median, ~quantile2(.x, probs = c(0.025, 0.975)))


med_vals = round(c(sum1$median[1], sum2$median[1], sum3$median[1], sum4$median[1]),2)
q2.5_vals = round(c(sum1$q2.5[1], sum2$q2.5[1], sum3$q2.5[1], sum4$q2.5[1]),2)
q97.5_vals = round(c(sum1$q97.5[1], sum2$q97.5[1], sum3$q97.5[1], sum4$q97.5[1]),2)
ess_vals = round(ess_vals, 1)


###############################################################################
###############################   Figures     ###############################
###############################################################################
## Sampler 1 and 2 with data model from King and Brooks (2008)
tthin = 100
xspace = 20
plot_inc = 2000
xthin = seq(burnin+1, maxmh, by = tthin)
pdf(paste0("Example1_combinatorial.pdf"), height = 6, width = 12)
par(mfrow = c(1, 2),
    oma = c(2.5, 4.0, 0.5, 0.5),
    mar = c(2.5, 0.5, 0.5, 0.5),
    mgp = c(1.5, 0.4, 0),
    tcl = -0.2,
    xpd = NA)

yaxis1 = range(c(out1[out1[, 3] %in% xthin, 1], 
                 out1b[out1b[, 3] %in% xthin, 1])) 
yaxis1 = c(max(0, xspace*(yaxis1[1]%/%xspace)), xspace*ceiling(yaxis1[2] / xspace))

sub = out1[out1[,2]==1 & out1[,3] %in% xthin, 1]
plot(sub, col = col_pal[1], ylab = "", xlab = "", type ='l', ylim = yaxis1, 
     yaxt = "n", xaxt = "n")
axis(2, at = seq(yaxis1[1], yaxis1[2], by = xspace), 
     labels = seq(yaxis1[1], yaxis1[2], by = xspace), las = 2)
axis(1, at = seq(0, maxmh/tthin, by = plot_inc), labels = FALSE)
text(x = seq(0, maxmh/tthin, by = plot_inc), 
     y = par("usr")[3] - 2, 
     labels = seq(0, maxmh/tthin, by = plot_inc), 
     srt = 45,                 
     adj = 1,                  
     xpd = TRUE)
for(ch in 1:nchain){
  sub = out1[out1[,2]==ch & out1[,3]%in% xthin, 1]
  lines(1:length(sub), sub, col = col_pal[ch])
}
place_label(dataset = out1, column = 1, pos = 1, ess_vals, q2.5_vals, q97.5_vals, med_vals, maxmh = maxmh, 
            tail_val = 2500, it_col = 3)

sub = out1b[out1b[,2]==1 & out1b[,3]%in%xthin, 1]
plot(sub, col = col_pal[1], ylab = "", xlab = "", type ='l', ylim = yaxis1, yaxt = "n", xaxt = "n")
axis(1, at = seq(0, maxmh/tthin, by = plot_inc), labels = FALSE)
text(x = seq(0, maxmh/tthin, by = plot_inc), 
     y = par("usr")[3] - 2, 
     labels = seq(0, maxmh/tthin, by = plot_inc), 
     srt = 45,                 
     adj = 1,                  
     xpd = TRUE) 
for(ch in 1:nchain){
  sub = out1b[out1b[,2]==ch & out1b[,3]%in% xthin, 1]
  lines(1:length(sub), sub, col = col_pal[ch])
}
place_label(dataset = out1b, column = 1, pos = 3, ess_vals, q2.5_vals, q97.5_vals, med_vals, maxmh = maxmh, 
            tail_val = 2500, it_col = 3)

mtext("N", side = 2, outer = TRUE, line = 1.2, las = 1)
mtext(paste0("Iteration (thinned every ", tthin, ")"), side = 1,
      outer = TRUE, line = 1.2)

dev.off()



## Figure 2 
## Sampler 1 and 2 with data model excluding combinatorial term

pdf(paste0("Example1_no_combinatorial.pdf"), height = 6, width = 12)
par(mfrow = c(1, 2),
    oma = c(2.5, 4.0, 0.5, 0.5),
    mar = c(2.5, 0.5, 0.5, 0.5),
    mgp = c(1.5, 0.4, 0),
    tcl = -0.2,
    xpd = NA)


yaxis2 = range(c(out2[out2[, 3] %in% xthin, 1], 
                 out2b[out2b[, 3] %in% xthin, 1])) 
yaxis2 = c(max(0, xspace*(yaxis2[1]%/%xspace)), xspace*ceiling(yaxis2[2] / xspace))

sub = out2[out2[,2]==1 & out2[,3]%in% xthin, 1]
plot(sub, ylab = "", xlab = "", col = col_pal[1], type = 'l', ylim = yaxis2, yaxt = "n", xaxt = "n")  
axis(2, at = seq(yaxis2[1], yaxis2[2], by = xspace), 
     labels = seq(yaxis2[1], yaxis2[2], by = xspace), las = 2)
axis(1, at = seq(0, maxmh/tthin, by = plot_inc), labels = FALSE)
text(x = seq(0, maxmh/tthin, by = plot_inc), 
     y = par("usr")[3] - 2, 
     labels = seq(0, maxmh/tthin, by = plot_inc), 
     srt = 45,                 
     adj = 1,                  
     xpd = TRUE)
for(ch in 1:nchain){
  sub = out2[out2[,2]==ch & out2[,3]%in% xthin, 1]
  lines(1:length(sub), sub, col = col_pal[ch])
}
place_label(dataset = out2, column = 1, pos = 2, ess_vals, q2.5_vals, q97.5_vals, med_vals, maxmh = maxmh, 
            tail_val = 2500, it_col = 3)

sub = out2b[out2b[,2]==1 & out2b[,3]%in% xthin, 1]
plot(sub, ylab = "", xlab = "", col = col_pal[1], type = 'l', ylim = yaxis2, yaxt = "n", xaxt = "n")  
axis(1, at = seq(0, maxmh/tthin, by = plot_inc), labels = FALSE)
text(x = seq(0, maxmh/tthin, by = plot_inc), 
     y = par("usr")[3] - 2, 
     labels = seq(0, maxmh/tthin, by = plot_inc), 
     srt = 45,                 
     adj = 1,                  
     xpd = TRUE)
for(ch in 1:nchain){
  sub = out2b[out2b[,2]==ch & out2b[,3]%in% xthin, 1]
  lines(1:length(sub), sub, col = col_pal[ch])
}
place_label(dataset = out2b, column = 1, pos = 4, ess_vals, q2.5_vals, q97.5_vals, med_vals, maxmh = maxmh, 
            tail_val = 2500, it_col = 3)
mtext("N", side = 2, outer = TRUE, line = 1.2, las = 1)
mtext(paste0("Iteration (thinned every ", tthin, ")"), side = 1,
      outer = TRUE, line = 1.2)
dev.off()
