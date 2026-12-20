#################################################################################
############################  Produce results  ################################## 
#################################################################################
source("Example3and4_functions.R")

col_pal = viridis::viridis(3, direction = -1)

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
missing_label = rbinom(n, 1, prob = 0)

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
missing_0 = list()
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
  
  A_0[[ch]] = cbind(temp_A[map[,2],], p_0[[ch]][map[,2]])
  A_0[[ch]] = cbind(cat_0[[ch]][map[,2]], A_0[[ch]])
  missing_0[[ch]] = c((missing_label == T), rep(T, N0[ch] - n))[map[,2]]
  
}

#################################################################################
##### Produce results for model M_h ordered by sex and observation history ######
#################################################################################

## generate unobserved individuals for initial value 
x_omega_L = do.call(rbind, lapply(1:L, function(ll) cbind(c(ll), x_omega)))
for(ch in 1:nchain){
  ## rearrange dataset by observations
  type_omega = vector("integer", N0[ch])
  for(ii in 1:N0[ch]){
    val = rep(1, nrow(x_omega_L))
    val_ii = A_0[[ch]][ii, 1:(times+1)]
    for(jj in 1:(times+1)){
      val= val*(val_ii[jj] == x_omega_L[, jj])
    }
    type_omega[ii] = which(val==1)
  }
  map = matrix(0, nrow = N0[ch], ncol = 2)
  map[,1] = 1:N0[ch]
  map[,2] = sort(type_omega, index.return = T)$ix
  
  A_0[[ch]] = A_0[[ch]][map[,2],]
  missing_0[[ch]] = missing_0[[ch]][map[,2]]
  
  split = list()
  split_missing = list()
  for(ll in 1:L){
    split[[ll]] = A_0[[ch]][A_0[[ch]][, 1]==ll, , drop=F]
    split_missing[[ll]] = missing_0[[ch]][A_0[[ch]][, 1]==ll]
  }
  A_0[[ch]] = split
  missing_0[[ch]] = split_missing
}

out1 = out2 = out3 = out4 = matrix(0, nrow = nchain*maxmh, ncol = L + 4)
counter1 = 1
for(ch in 1:nchain){
  label_counts = sapply(1:L, function(ll) sum(cat_0[[ch]]==ll))
  out1[counter1, ] = out2[counter1,] = out3[counter1, ] = out4[counter1, ] =
    c(N0[ch], label_counts, ch, 1, counter1)  
  counter1 = counter1 + 1
}
counter4 = counter3 = counter2 = counter1

N_current1 = N_current2 = N_current3 = N_current4 = N0
data1 = data2 = data3 = data4 = A_0
missing1 = missing2 = missing3 = missing4 = missing_0

for(it in 2:maxmh){
  for(ch in 1:nchain){
    
    temp1 = RJ_ordered_sep_sampler(N = N_current1[ch], n = n, data = data1[[ch]], 
                                   alpha = alpha_val, beta = beta_val, times = times, 
                                   missing = missing1[[ch]], x_omega_L = x_omega_L,
                                   L = L, pi = prob_l, combinatorial = 1)
    N_current1[ch] = temp1[[1]]
    data1[[ch]] = temp1[[2]]
    missing1[[ch]] = temp1[[3]]
    data1[[ch]] = update_p_sep_i(N = N_current1[ch], x = data1[[ch]], alpha = alpha_val,
                                 beta = beta_val, times = times, L = L)
    label_counts = sapply(1:L, function(ll) nrow(data1[[ch]][[ll]]))
    out1[counter1, ] = c(temp1[[1]], label_counts, ch, it, counter1)
    counter1 = counter1 + 1
    
    temp2 = RJ_ordered_sep_sampler(N = N_current2[ch], n, data = data2[[ch]], alpha = alpha_val, 
                                   beta = beta_val, times = times,  
                                   missing = missing2[[ch]], x_omega_L = x_omega_L,
                                   L = L, pi = prob_l, combinatorial = 2)
    N_current2[ch] = temp2[[1]]
    data2[[ch]] = temp2[[2]]
    missing2[[ch]] = temp2[[3]]
    data2[[ch]] = update_p_sep_i(N = N_current2[ch], x = data2[[ch]], alpha = alpha_val, 
                                 beta = beta_val, times = times, L=L)
    label_counts = sapply(1:L, function(ll) nrow(data2[[ch]][[ll]]))
    out2[counter2, ] = c(temp2[[1]], label_counts, ch, it, counter2)
    counter2 = counter2 + 1
    
    temp3 = RJ_ordered_sep_sampler(N = N_current3[ch], n = n, data = data3[[ch]], 
                                   alpha = alpha_val, beta = beta_val, times = times,  
                                   missing = missing3[[ch]], x_omega_L = x_omega_L,
                                   L = L, pi = prob_l, combinatorial = 3)
    N_current3[ch] = temp3[[1]]
    data3[[ch]] = temp3[[2]]
    missing3[[ch]] = temp3[[3]]
    data3[[ch]] = update_p_sep_i(N = N_current3[ch], x = data3[[ch]], alpha = alpha_val, 
                                 beta = beta_val, times = times, L = L)
    label_counts = sapply(1:L, function(ll) nrow(data3[[ch]][[ll]]))
    out3[counter3, ] = c(temp3[[1]], label_counts, ch, it, counter3)
    counter3 = counter3 + 1
    
    temp4 = RJ_ordered_sep_sampler(N = N_current4[ch], n = n, data = data4[[ch]], 
                                   alpha = alpha_val, beta = beta_val, times = times,  
                                   missing = missing4[[ch]], x_omega_L = x_omega_L, 
                                   L = L, pi = prob_l, combinatorial = 4)
    N_current4[ch] = temp4[[1]]
    data4[[ch]] = temp4[[2]]
    missing4[[ch]] = temp4[[3]]
    data4[[ch]] = update_p_sep_i(N = N_current4[ch], x = data4[[ch]], alpha = alpha_val, beta = beta_val, times = times, L = L)
    label_counts = sapply(1:L, function(ll) nrow(data4[[ch]][[ll]]))
    out4[counter4, ] = c(temp4[[1]], label_counts, ch, it, counter4)
    counter4 = counter4 + 1
    
  }  
}

draws_combo1 = as.data.frame(out1[out1[,L+3]>burnin, ])
colnames(draws_combo1) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo1 <- as_draws_df(draws_combo1)

draws_combo2 = as.data.frame(out2[out2[,L+3]>burnin, ])
colnames(draws_combo2) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo2 <- as_draws_df(draws_combo2)

draws_combo3 = as.data.frame(out3[out3[,L+3]>burnin, ])
colnames(draws_combo3) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo3 <- as_draws_df(draws_combo3)

draws_combo4 = as.data.frame(out4[out4[,L+3]>burnin, ])
colnames(draws_combo4) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo4 <- as_draws_df(draws_combo4)

sum1 = summarise_draws(draws_combo1, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum2 = summarise_draws(draws_combo2, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum3 = summarise_draws(draws_combo3, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum4 = summarise_draws(draws_combo4, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))


## produce plot
pop_label = expression(N, N[f], N[m])
xspace = 10
for(uu in 1:3){
  
  ess_vals = round(c(sum1$ess_bulk[uu], sum2$ess_bulk[uu], sum3$ess_bulk[uu], sum4$ess_bulk[uu]))
  
  med_vals = round(c(sum1$median[uu], sum2$median[uu], sum3$median[uu], sum4$median[uu]),2)
  q2.5_vals = round(c(sum1$q2.5[uu], sum2$q2.5[uu], sum3$q2.5[uu], sum4$q2.5[uu]),2)
  q97.5_vals = round(c(sum1$q97.5[uu], sum2$q97.5[uu], sum3$q97.5[uu], sum4$q97.5[uu]),2)
  
  
  pdf(paste0("Ex_separated_", uu, ".pdf"), height = 3, width = 9)
  
  # Reduce individual plot margins and reserve space for shared axis labels
  par(mfrow = c(1, 4),
      oma = c(2.5, 4.0, 0.5, 0.5),
      mar = c(2.5, 0.5, 0.5, 0.5),
      mgp = c(1.5, 0.4, 0),
      tcl = -0.2,
      xpd = NA)
  
  yaxis1 = range(c(out1[out1[, L+3] %in% xthin, uu], 
                   out2[out2[, L+3] %in% xthin, uu], 
                   out3[out3[, L+3] %in% xthin, uu],
                   out4[out4[, L+3] %in% xthin, uu]))
  yaxis1 = c(max(0, xspace*(yaxis1[1]%/%xspace)), xspace*ceiling(yaxis1[2]/xspace))
  
  # First plot
  sub = out1[out1[,L+2]==1 & out1[,L+3]%in% xthin, uu]
  plot(sub, col = col_pal[1],
       ylab = "", xlab = "", xaxt = "n", yaxt = "n",
       type = 'l', ylim = yaxis1)
  axis(2, at = seq(yaxis1[1], yaxis1[2], by = xspace), 
       labels = seq(yaxis1[1], yaxis1[2], by = xspace), las = 2)
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 2, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  for(ch in 1:nchain){
    sub = out1[out1[,L+2]==ch & out1[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out1, column = uu, pos = 1,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  # Second plot
  sub = out2[out2[,L+2]==1 & out2[,L+3]%in% xthin, uu]
  plot(sub, ylab = "", xlab = "",
       col = col_pal[1], type = 'l', ylim = yaxis1, yaxt = "n", xaxt = "n")
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 2, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  for(ch in 1:nchain){
    sub = out2[out2[,L+2]==ch & out2[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out2, column = uu, pos = 2,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  sub = out3[out3[,L+2]==1 & out3[,L+3]%in% xthin, uu]
  plot(sub, col = col_pal[1],
       ylab = "", xlab = "",
       type = 'l', ylim = yaxis1, yaxt = "n", xaxt = "n")
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 2, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  for(ch in 1:nchain){
    sub = out3[out3[,L+2]==ch & out3[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out3, column = uu, pos = 3,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  sub = out4[out4[,L+2]==1 & out4[,L+3]%in% xthin, uu]
  plot(sub, col = col_pal[1],
       ylab = "", xlab = "",
       type = 'l', ylim = yaxis1, yaxt = "n", xaxt = "n")
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 2, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  
  for(ch in 1:nchain){
    sub = out4[out4[,L+2]==ch & out4[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out4, column = uu, pos = 4,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  # Shared axis labels
  mtext(pop_label[uu], side = 2, outer = TRUE, line = 1.2, las = 1)
  mtext(paste0("Iteration (thinned every ", tthin, ")"), side = 1,
        outer = TRUE, line = 1.2)
  
  dev.off() 
}

## example 4: ordered observed set, unordered unobserved
## rearrange data for scheme
zero_obs = (rowSums(x_omega_L[,-1,drop=F])==0)
x_omega_L = rbind(x_omega_L[!zero_obs,,drop=F], x_omega_L[zero_obs,, drop=F])
for(ch in 1:nchain){
  A_0[[ch]] = do.call(rbind, A_0[[ch]])
  missing_0[[ch]] = unlist(missing_0[[ch]])
  ## rearrange dataset by observations
  type_omega = vector("integer", N0[ch])
  for(ii in 1:N0[ch]){
    val = rep(1, nrow(x_omega_L))
    val_ii = A_0[[ch]][ii, 1:(times+1)]
    for(jj in 1:(times+1)){
      val= val*(val_ii[jj] == x_omega_L[, jj])
    }
    type_omega[ii] = which(val==1)
  }
  map = matrix(0, nrow = N0[ch], ncol = 2)
  map[,1] = 1:N0[ch]
  map[,2] = sort(type_omega, index.return = T)$ix
  
  A_0[[ch]] = A_0[[ch]][map[,2],]
  missing_0[[ch]] = missing_0[[ch]][map[,2]]
  
}


## set up storage
out1 = out2 = out3 = out4 = matrix(0, nrow = nchain*maxmh, ncol = L + 4)
counter1 = 1
for(ch in 1:nchain){
  label_counts = sapply(1:L, function(ll) sum(cat_0[[ch]]==ll))
  out1[counter1, ] = out2[counter1,] = out3[counter1, ] = out4[counter1, ] = 
    c(N0[ch], label_counts, ch, 1, counter1)  
  counter1 = counter1 + 1
}
counter4 = counter3 = counter2 = counter1

## run MCMC
N_current1 = N_current2 = N_current3  = N_current4 = N0
data1 = data2 = data3 = data4 = A_0
missing1 = missing2 = missing3 = missing4 = missing_0
for(it in 2:maxmh){
  for(ch in 1:nchain){
    
    temp1 = RJ_tail_sampler(times=times, N = N_current1[ch], n=n, data = data1[[ch]], pi = prob_l, 
                            alpha = alpha_val, beta = beta_val, L=L, x_omega_L = x_omega_L,
                            sampler = 1, combinatorial = 1, label_est = TRUE)
    N_current1[ch] = temp1[[1]]
    data1[[ch]] = temp1[[2]]
    data1[[ch]] = update_p_sep_i(N = N_current1[ch], x = data1[[ch]], 
                                 alpha = alpha_val, beta = beta_val, 
                                 times = times, L = L, separated = FALSE)
    data1[[ch]] = update_L(N = N_current1[ch], x = data1[[ch]], L, prob_l, times)
    label_counts = sapply(1:L, function(ll) sum(data1[[ch]][,1]==ll))
    out1[counter1, ] = c(temp1[[1]], label_counts, ch, it, counter1)
    counter1 = counter1 + 1
    
    temp2 = RJ_tail_sampler(times=times, N = N_current2[ch], n=n, data = data2[[ch]], pi = prob_l, 
                            alpha = alpha_val, beta = beta_val, L=L, x_omega_L = x_omega_L,
                            sampler = 1, combinatorial = 2, label_est = TRUE)
    N_current2[ch] = temp2[[1]]
    data2[[ch]] = temp2[[2]]
    data2[[ch]] = update_p_sep_i(N = N_current2[ch], x = data2[[ch]], 
                                 alpha = alpha_val, beta = beta_val, 
                                 times = times, L=L, separated = F)
    data2[[ch]] = update_L(N = N_current2[ch], x = data2[[ch]], L, prob_l, times)
    label_counts = sapply(1:L, function(ll) sum(data2[[ch]][,1]==ll))
    out2[counter2, ] = c(temp2[[1]], label_counts, ch, it, counter2)
    counter2 = counter2 + 1
    
    temp3 = RJ_tail_sampler(times=times, N = N_current3[ch], n=n, data = data3[[ch]], pi = prob_l, 
                            alpha = alpha_val, beta = beta_val, L=L, x_omega_L = x_omega_L,
                            sampler = 1, combinatorial = 3, label_est = TRUE)
    N_current3[ch] = temp3[[1]]
    data3[[ch]] = temp3[[2]]
    data3[[ch]] = update_p_sep_i(N = N_current3[ch], x = data3[[ch]], alpha = alpha_val, 
                                 beta = beta_val, times = times, L = L,  separated = F)
    data3[[ch]] = update_L(N = N_current3[ch], x = data3[[ch]], L, prob_l, times)
    label_counts = sapply(1:L, function(ll) sum(data3[[ch]][,1]==ll))
    out3[counter3, ] = c(temp3[[1]], label_counts, ch, it, counter3)
    counter3 = counter3 + 1
    
    temp4 = RJ_tail_sampler(times=times, N = N_current4[ch], n=n, data = data4[[ch]], pi = prob_l, 
                            alpha = alpha_val, beta = beta_val, L=L, x_omega_L = x_omega_L,
                            sampler = 1, combinatorial = 4, label_est = TRUE)
    N_current4[ch] = temp4[[1]]
    data4[[ch]] = temp4[[2]]
    data4[[ch]] = update_p_sep_i(N = N_current4[ch], x = data4[[ch]], alpha = alpha_val, 
                                 beta = beta_val, times = times, L = L,  separated = F)
    data4[[ch]] = update_L(N = N_current4[ch], x = data4[[ch]], L, prob_l, times)
    label_counts = sapply(1:L, function(ll) sum(data4[[ch]][,1]==ll))
    out4[counter4, ] = c(temp4[[1]], label_counts, ch, it, counter4)
    counter4 = counter4 + 1
    
  }  
}

## produce diagnostics
draws_combo1 = as.data.frame(out1[out1[,L+3]>burnin, ])
colnames(draws_combo1) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo1 <- as_draws_df(draws_combo1)

draws_combo2 = as.data.frame(out2[out2[,L+3]>burnin, ])
colnames(draws_combo2) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo2 <- as_draws_df(draws_combo2)

draws_combo3 = as.data.frame(out3[out3[,L+3]>burnin, ])
colnames(draws_combo3) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo3 <- as_draws_df(draws_combo3)

draws_combo4 = as.data.frame(out4[out4[,L+3]>burnin, ])
colnames(draws_combo4) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo4 <- as_draws_df(draws_combo4)

sum1 = summarise_draws(draws_combo1, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum2 = summarise_draws(draws_combo2, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum3 = summarise_draws(draws_combo3, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum4 = summarise_draws(draws_combo4, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))

## produce plot
pop_label = expression(N, N[f], N[m])
xspace = 20
for(uu in 1:3){
  
  ess_vals = round(c(sum1$ess_bulk[uu], sum2$ess_bulk[uu], sum3$ess_bulk[uu], sum4$ess_bulk[uu]))
  
  med_vals = round(c(sum1$median[uu], sum2$median[uu], sum3$median[uu], sum4$median[uu]),2)
  q2.5_vals = round(c(sum1$q2.5[uu], sum2$q2.5[uu], sum3$q2.5[uu], sum4$q2.5[uu]),2)
  q97.5_vals = round(c(sum1$q97.5[uu], sum2$q97.5[uu], sum3$q97.5[uu], sum4$q97.5[uu]),2)
  
  pdf(paste0("Ex_unordered_", uu, ".pdf"), height = 3.2, width = 9)
  
  # Reduce individual plot margins and reserve space for shared axis labels
  par(mfrow = c(1, 4),
      oma = c(2.5, 3.0, 0.5, 0.5),
      mar = c(2.5, 0.5, 0.5, 0.5),
      mgp = c(1.5, 0.4, 0),
      tcl = -0.2,
      xpd = NA)
  
  yaxis1 = range(c(out1[out1[, L+3] %in% xthin, uu], 
                   out2[out2[, L+3] %in% xthin, uu], 
                   out3[out3[, L+3] %in% xthin, uu],
                   out4[out4[, L+3] %in% xthin, uu]))
  yaxis1 = c(max(0, xspace*(yaxis1[1]%/%xspace)), xspace*ceiling(yaxis1[2]/xspace))
  
  # First plot
  sub = out1[out1[,L+2]==1 & out1[,L+3]%in% xthin, uu]
  plot(sub, col = col_pal[1],
       ylab = "", xlab = "", xaxt = "n", yaxt = "n", 
       type = 'l', ylim = yaxis1)
  axis(2, at = seq(yaxis1[1], yaxis1[2], by = xspace), 
       labels = seq(yaxis1[1], yaxis1[2], by = xspace), las = 2)
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 3, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  for(ch in 1:nchain){
    sub = out1[out1[,L+2]==ch & out1[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out1, column = uu, pos = 1,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  # Second plot
  sub = out2[out2[,L+2]==1 & out2[,L+3]%in% xthin, uu]
  plot(sub, ylab = "", xlab = "",
       col = col_pal[1], type = 'l', ylim = yaxis1, yaxt = "n", xaxt = "n")
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 3, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  for(ch in 1:nchain){
    sub = out2[out2[,L+2]==ch & out2[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out2, column = uu, pos = 2,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  sub = out3[out3[,L+2]==1 & out3[,L+3]%in% xthin, uu]
  plot(sub, col = col_pal[1],
       ylab = "", xlab = "",
       type = 'l', ylim = yaxis1, yaxt = "n", xaxt = "n")
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 3, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  for(ch in 1:nchain){
    sub = out3[out3[,L+2]==ch & out3[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out3, column = uu, pos = 3,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  sub = out4[out4[,L+2]==1 & out4[,L+3]%in% xthin, uu]
  plot(sub, col = col_pal[1],
       ylab = "", xlab = "",
       type = 'l', ylim = yaxis1, yaxt = "n", xaxt = "n")
  axis(1, at = seq(0, 10000, by = 2000), labels = FALSE)
  text(x = seq(0, 10000, by = 2000), 
       y = par("usr")[3] - 3, 
       labels = seq(0, 10000, by = 2000), 
       srt = 45,                 
       adj = 1,                  
       xpd = TRUE) 
  for(ch in 1:nchain){
    sub = out4[out4[,L+2]==ch & out4[,L+3]%in% xthin, uu]
    lines(1:length(sub), sub, col = col_pal[ch])
  }
  place_label(dataset = out4, column = uu, pos = 4,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin)
  
  # Shared axis labels
  mtext(pop_label[uu], side = 2, outer = TRUE, line = 1.2, las = 2)
  mtext(paste0("Iteration (thinned every ", tthin, ")"), side = 1,
        outer = TRUE, line = 1.2)
  
  dev.off() 
}