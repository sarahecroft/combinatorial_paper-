#################################################################################
############################  Produce results  ################################## 
#################################################################################

## source functions
source("~/Library/CloudStorage/OneDrive-UniversityofOtago/Documents/Close_kin_sandpit/combinatorial/Example3and4_functions.R")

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
prob_l = c(0.75, 0.25)
prob_missing = 0.45

## generate observations from population
sim_pop = sim_pop_Mh(N=trueN, alpha = alpha_val, beta = beta_val, times, L = L, prob_l = prob_l)
x = sim_pop[[1]]
x = x[rowSums(x)>0, ]
n = nrow(x)
cat = sim_pop[[3]][rowSums(sim_pop[[1]])>0]
missing_ind = (1:n)[rbinom(n, 1, prob = prob_missing)==1]

## generate initial values for each chain
A0 = list()
N0 = nrow(x) + extraDistr::rtpois(nchain, 20, 0)
x_omega_obs = matrix(c(1, 1, 1, 
                       1, 1, 0, 
                       1, 0, 1, 
                       1, 0, 0, 
                       0, 1, 1, 
                       0, 1, 0, 
                       0, 0, 1), ncol = 3, byrow=T)
x_omega = do.call(rbind, lapply(1:L, function(ll) cbind(c(ll), x_omega_obs)))
x_omega = rbind(x_omega, matrix(c(1:L, rep(0, L*times)), nrow = L, ncol = times+1))
x_omega_L = x_omega

A_0 = list()
p_0 = list()
cat_0 = list()
missing_0 = list()
for(ch in 1:nchain){
  temp_A = matrix(0, nrow = N0[ch], ncol = times)
  temp_A[1:n, 1:times] = x
  p_0[[ch]] = rbeta(N0[[ch]], alpha_val, beta_val)
  cat_0[[ch]] = c(cat, sample(1:L, N0[ch]-n, replace=T))
  cat_0[[ch]][missing_ind] = sample(1:L, length(missing_ind), replace=T)
  ## rearrange dataset by observations
  type_omega = vector("integer", N0[ch])
  for(ii in 1:N0[ch]){
    val = rep(1, nrow(x_omega))
    vec = c(cat_0[[ch]][ii], temp_A[ii, ])
    for(jj in 1:(times+1)){
      val= val*(vec[jj] == x_omega[, jj])
    }
    type_omega[ii] = which(val==1)
  }
  map = matrix(0, nrow = N0[ch], ncol = 2)
  map[,1] = 1:N0[ch]
  map[,2] = sort(type_omega, index.return = T)$ix
  
  A_0[[ch]] = cbind(temp_A[map[,2],], p_0[[ch]][map[,2]])
  A_0[[ch]] = cbind(cat_0[[ch]][map[,2]], A_0[[ch]])
  missing_0[[ch]] = vector("logical", N0[ch])
  missing_0[[ch]][1:N0[ch]>n] = TRUE
  missing_0[[ch]][missing_ind] = TRUE
  missing_0[[ch]] = missing_0[[ch]][map[,2]]
  
}

## precompute per-chain fixed indices I_omega for missing-sex rows and fixed complete-record counts
match_obs_hist = function(mat, x_omega_obs, times){
  sapply(seq_len(nrow(mat)), function(ii){
    val = rep(TRUE, nrow(x_omega_obs))
    for(jj in seq_len(times)){
      val = val & (mat[ii, 1 + jj] == x_omega_obs[, jj])
    }
    which(val)
  })
}

n_hist_obs = nrow(x_omega_obs)
missing_omega_idx = lapply(seq_len(nchain), function(ch) vector("list", n_hist_obs))
n_omega_mis = integer(n_hist_obs)
n_com_omega_L = matrix(0L, nrow = n_hist_obs, ncol = L)

n_com = sum(!missing_0[[1]][1:n])
n_mis = sum(missing_0[[1]][1:n])

if(n_com > 0){
  com_idx = which(!missing_0[[1]][1:n])
  com_hist = match_obs_hist(A_0[[1]][com_idx, , drop = FALSE], x_omega_obs, times)
  for(cc in seq_len(n_hist_obs)){
    for(ll in seq_len(L)){
      n_com_omega_L[cc, ll] = sum(com_hist == cc & A_0[[1]][com_idx, 1L] == ll)
    }
  }
}
if(n_mis > 0){
  for(ch in seq_len(nchain)){
    mis_idx_all = which(missing_0[[ch]][1:n])
    mis_hist = match_obs_hist(A_0[[ch]][mis_idx_all, , drop = FALSE], x_omega_obs, times)
    for(cc in seq_len(n_hist_obs)){
      missing_omega_idx[[ch]][[cc]] = mis_idx_all[mis_hist == cc]
    }
  }
  n_omega_mis = lengths(missing_omega_idx[[1]])
}

## setup storage
out1 = out2 = out3 = out4 = matrix(0, nrow = nchain*maxmh, ncol = L + 4)
counter1 = 1
for(ch in 1:nchain){
  label_counts = sapply(1:L, function(ll) sum(cat_0[[ch]]==ll))
  out1[counter1, ] = out2[counter1,] = out3[counter1, ] = out4[counter1, ] = 
    c(N0[ch], label_counts, ch, 1, counter1)  
  counter1 = counter1 + 1
}
counter4 = counter3 = counter2 = counter1

N_current1 = N_current2 = N_current3  = N_current4 = N0
data1 = data2 = data3 = data4 = A_0
missing1 = missing2 = missing3 = missing4 = missing_0

## run MCMC
for(it in 2:maxmh){
  for(ch in 1:nchain){
    
    temp1 = RJ_tail_sampler(times=times, N = N_current1[ch], n=n, data = data1[[ch]], pi = prob_l, 
                            alpha = alpha_val, beta = beta_val, L=L, x_omega_L = x_omega_L,
                            sampler = 1, combinatorial = 4, label_est = TRUE, missing = missing1[[ch]])
    N_current1[ch] = temp1[[1]]
    data1[[ch]] = temp1[[2]]
    missing1[[ch]] = temp1[[3]]
    data1[[ch]] = update_p_sep_i(N = N_current1[ch], x = data1[[ch]], 
                                 alpha = alpha_val, beta = beta_val, 
                                 times = times, L = L, separated = FALSE)
    data1[[ch]] = update_L(N = N_current1[ch], x = data1[[ch]], L, prob_l, times, missing = missing1[[ch]])
    label_counts = sapply(1:L, function(ll) sum(data1[[ch]][,1]==ll))
    out1[counter1, ] = c(temp1[[1]], label_counts, ch, it, counter1)
    counter1 = counter1 + 1
    
    temp3 = RJ_tail_sampler(times=times, N = N_current3[ch], n=n, data = data3[[ch]], pi = prob_l, 
                            alpha = alpha_val, beta = beta_val, L=L, x_omega_L = x_omega_L,
                            sampler = 1, combinatorial = 4, label_est = TRUE, missing = missing3[[ch]])
    N_current3[ch] = temp3[[1]]
    data3[[ch]] = temp3[[2]]
    missing3[[ch]] = temp3[[3]]
    data3[[ch]] = update_p_sep_i(N = N_current3[ch], x = data3[[ch]], alpha = alpha_val, 
                                 beta = beta_val, times = times, L = L,  separated = F)
    data3[[ch]] = update_missing_label(N = N_current3[ch], n = n, data = data3[[ch]],
                                       missing_omega_idx = missing_omega_idx[[ch]],
                                       n_omega_mis = n_omega_mis,
                                       n_com_omega_L = n_com_omega_L,
                                       L = L, prob_l = prob_l, combinatorial = 4)
    label_counts = sapply(1:L, function(ll) sum(data3[[ch]][,1]==ll))
    out3[counter3, ] = c(temp3[[1]], label_counts, ch, it, counter3)
    counter3 = counter3 + 1
    
    temp4 = RJ_tail_sampler(times=times, N = N_current4[ch], n=n, data = data4[[ch]], pi = prob_l, 
                            alpha = alpha_val, beta = beta_val, L=L, x_omega_L = x_omega_L,
                            sampler = 1, combinatorial = 5, label_est = TRUE, missing = missing4[[ch]])
    N_current4[ch] = temp4[[1]]
    data4[[ch]] = temp4[[2]]
    missing4[[ch]] = temp4[[3]]
    data4[[ch]] = update_p_sep_i(N = N_current4[ch], x = data4[[ch]], alpha = alpha_val, 
                                 beta = beta_val, times = times, L = L,  separated = F)
    data4[[ch]] = update_missing_label(N = N_current4[ch], n = n, data = data4[[ch]],
                                       missing_omega_idx = missing_omega_idx[[ch]],
                                       n_omega_mis = n_omega_mis,
                                       n_com_omega_L = n_com_omega_L,
                                       L = L, prob_l = prob_l, combinatorial = 5)
    label_counts = sapply(1:L, function(ll) sum(data4[[ch]][,1]==ll))
    out4[counter4, ] = c(temp4[[1]], label_counts, ch, it, counter4)
    counter4 = counter4 + 1
    
  }  
}

## produce diagnostics
draws_combo1 = as.data.frame(out1[out1[,L+3]>burnin, ])
colnames(draws_combo1) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo1 <- as_draws_df(draws_combo1)

draws_combo3 = as.data.frame(out3[out3[,L+3]>burnin, ])
colnames(draws_combo3) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo3 <- as_draws_df(draws_combo3)

draws_combo4 = as.data.frame(out4[out4[,L+3]>burnin, ])
colnames(draws_combo4) = c("N", paste0("A", 1:L), ".chain", ".iteration", ".draw")
draws_combo4 <- as_draws_df(draws_combo4)

sum1 = summarise_draws(draws_combo1, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum3 = summarise_draws(draws_combo3, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))
sum4 = summarise_draws(draws_combo4, ess_bulk, median, ~quantile2(.x, probs = c(0.025, 0.975)))

## create plot
pop_label = expression(N, N[f], N[m])
xspace = 10
pdf(paste0("Ex_missing.pdf"), height = 7, width = 9)
par(mfrow = c(3, 3),
    oma = c(2.5, 3.0, 0.5, 0.5),
    mar = c(2.5, 0.5, 0.5, 0.5),
    mgp = c(1.5, 0.4, 0),
    tcl = -0.2,
    xpd = NA)
for(uu in 1:3){
  
  ess_vals = round(c(sum1$ess_bulk[uu], sum3$ess_bulk[uu], sum4$ess_bulk[uu]))
  
  med_vals = round(c(sum1$median[uu], sum3$median[uu], sum4$median[uu]),2)
  q2.5_vals = round(c(sum1$q2.5[uu], sum3$q2.5[uu], sum4$q2.5[uu]),2)
  q97.5_vals = round(c(sum1$q97.5[uu], sum3$q97.5[uu], sum4$q97.5[uu]),2)
  
  yaxis1 = range(c(out1[out1[, L+3] %in% xthin, uu], 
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
              maxmh = maxmh, tail_val = burnin, label_type = pop_label[uu])
  mtext(pop_label[uu], side = 2, line = 1.6, las = 2)
  
  
  # Second plot
  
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
  place_label(dataset = out3, column = uu, pos = 2,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin, label_type = pop_label[uu])
  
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
  place_label(dataset = out4, column = uu, pos = 3,
              ess_vals, q2.5_vals, q97.5_vals, med_vals,
              maxmh = maxmh, tail_val = burnin, label_type = pop_label[uu])
  
}
mtext(paste0("Iteration (thinned every ", tthin, ")"), side = 1,
      outer = TRUE, line = 1.2)
dev.off() 

