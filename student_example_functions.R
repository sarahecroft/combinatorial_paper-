require(posterior)
require(extraDistr)
options(scipen = 999)

###############################################################################
#################################  Functions ##################################
###############################################################################

## plotting helper for text overlay
place_label = function(dataset, column, pos, ess_vals, q2.5_vals, q97.5_vals, med_vals, maxmh, tail_val = NULL, it_col = L+3){
  
  if(is.null(tail_val)){
    tail_set = 1:nrow(dataset)
  } else {
    tail_set = which(dataset[, it_col] > (maxmh - tail_val))
  }
  
  usr <- par("usr")
  
  ymax_trace <- max(dataset[tail_set, column])
  ymin_trace <- min(dataset[tail_set, column])
  
  space_top    <- usr[4] - ymax_trace
  space_bottom <- ymin_trace - usr[3]
  
  use_top <- space_top > space_bottom
  if(use_top){
    x0 <- usr[2] - 0.02 * diff(usr[1:2])
    y0 <- usr[4] - 0.02 * diff(usr[3:4])
    
    dy <- strheight("M") * 1.2
    
    text(x0, y0 -2*dy,
         bquote(ESS == .(ess_vals[pos])),
         adj = c(1, 1))
    
    text(x0, y0,
         bquote(hat(N) == .(med_vals[pos])* " (" * "95% CI: (" * .(q2.5_vals[pos]) * ", " *
                  .(q97.5_vals[pos]) * "))"),
         adj = c(1, 1)) 
  } else {
    x0 <- usr[2] - 0.02 * diff(usr[1:2])
    y0 <- usr[3] + 0.02 * diff(usr[3:4])
    
    dy <- strheight("M") * 1.2
    
    text(x0, y0 +1.5*dy,
         bquote(ESS == .(ess_vals[pos])),
         adj = c(1, 1))
    
    text(x0, y0 + 3.5*dy,
         bquote(hat(N) == .(med_vals[pos])* " (" * "95% CI: (" * .(q2.5_vals[pos]) * ", " *
                  .(q97.5_vals[pos]) * "))"),
         adj = c(1, 1)) 
  }
}


## simulate observations from population under the model
sim_pop_Mh = function(N, alpha, beta, times, L = NULL, prob_l = NULL){
  
  if(!is.null(L) & is.null(prob_l)) prob_l = rep(1/L, L)
  
  p_i = rbeta(1, alpha, beta)
  xdat = matrix(0, nrow = N, ncol = times)
  for(ii in 1:N){
    for(jj in 1:times){
      xdat[ii, jj] = rbinom(1, 1, p_i)
    }
  }
  if(!is.null(L)){
    cat = sample(1:L, N, prob = prob_l, replace = T)
    return(list(xdat, p_i, cat))
  }
  return(list(xdat, p_i))
}
## update capture probabilities 
update_p_i = function(N, x, alpha, beta, times, known = NULL){
  
  if(is.null(known)){
    known = rep(F, N)
  }
  
  for(ii in 1:N){
    if(known[ii]) next
    obs = sum(x[ii, ])
    
    x[ii, times + 1] = rbeta(1, shape1 = obs + alpha, shape2 = times - obs + beta)
    
  }
  return(x)
}
## calculate likelihood ratio for M_h model for proposed move N to Nstar
calc_likeli_Mh = function(N, x, Nstar, xstar, alpha, beta, times, combinatorial = 1, 
                          log_prob=F, cat = NULL, catstar = NULL, L = NULL, prob_l = NULL, label = F){
  
  obs_per = rowSums(x[, 1:times])
  obs_per_star = rowSums(xstar[, 1:times])
  
  p_i = x[, times + 1]
  p_istar = xstar[, times + 1]
  
  prior_ratio = log(N) - log(Nstar)
  
  likeli = sum(log(p_istar^obs_per_star*(1-p_istar)^(times - obs_per_star))) -
    sum(log(p_i^obs_per*(1-p_i)^(times - obs_per))) +
    sum(dbeta(p_istar, alpha, beta, log = T)) - 
    sum(dbeta(p_i, alpha, beta, log = T)) 
  
  if(label) {
    pop_labelstar = sapply(1:L, function(jj) sum(catstar == jj))
    pop_label = sapply(1:L, function(jj) sum(cat == jj))
    
    likeli = likeli + 
      log(prod(prob_l^(pop_labelstar-pop_label)))
  }
  
  if(combinatorial==1){
    if(N < Nstar){
      likeli = likeli + 
        log(prod((N+1):Nstar)) - 
        log(prod((N+1-n):(Nstar-n)))
    }
    if(N > Nstar){
      likeli = likeli -
        log(prod((Nstar+1):N)) + 
        log(prod((Nstar+1-n):(N-n)))
      
    }
  } else if (combinatorial == 2){
    
    pop_labelstar = sapply(1:L, function(jj) sum(catstar == jj))
    pop_label = sapply(1:L, function(jj) sum(cat == jj))
    
    pop_label_unobsstar = sapply(1:L, function(jj) sum(catstar == jj & obs_per_star == 0))
    pop_label_unobs = sapply(1:L, function(jj) sum(cat == jj & obs_per == 0))
    
    idx = which(pop_labelstar != pop_label)
    
    upp = low = 1
    for(ll in idx){
      if(pop_labelstar[ll] > pop_label[ll]) {
        upp = prod((pop_label[ll]+1):pop_labelstar[ll])
        low = prod((pop_label_unobs[ll]+1):pop_label_unobsstar[ll])
      } else if (pop_labelstar[ll] < pop_label[ll]) {
        low = prod((pop_labelstar[ll]+1):pop_label[ll])
        upp = prod((pop_label_unobsstar[ll]+1):pop_label_unobs[ll])
      } 
    }
    
    likeli = likeli + 
      log(upp) - 
      log(low) + 
      prior_ratio
  }
  
  if(log_prob){
    return(likeli)
  } else {
    return(exp(likeli))
  }
}
## propose Metropolis-Hastings step 
## sampler = 1 for student A, sampler = 2 for student B
## sampler = 3 only proposes to remove unobserved individuals
## combinatorial = 1 to specify data model in King and Brooks (2008), otherwise fits data model without combinatorial term
update_N = function(N, n, data, alpha, beta, times, sampler = 1, combinatorial = 1, label = F, cat = NULL, L = NULL, prob_l = NULL){
  
  up = rbinom(1, 1, 0.5)
  jump_size = extraDistr::rtpois(1, 3, 0)
  
  Nstar = N + jump_size*up - jump_size*(1-up)
  
  Ju_upp = 1
  Ju_low = 1
  
  observed_ind = rowSums(data[, 1:times])>0
  
  data_star = matrix(0, nrow = Nstar, ncol = times+1)
  if(label) cat_star = vector("integer", Nstar) else cat_star = NULL
  acceptance = 0
  if(Nstar > N){
    
    if(sampler == 1){
      pos = (N+1):Nstar
    } else if (sampler %in% c(2,3)){
      pos_positions = 1:Nstar
      pos_index = sample(1:length(pos_positions), jump_size)
      pos = pos_positions[pos_index]
      if(sampler==3){
        Ju_low = 1/prod((Nstar) :(N+1) )
        Ju_upp = 1/prod(Nstar-n - 0:(jump_size-1)) 
      }
    }
    data_star[-pos, ] = data
    if(label) {
      cat_star[-pos] = cat
      cat_star[pos] = sample(1:L, jump_size, replace=T, prob = prob_l)
    }
    
    data_star[pos, times + 1] = rbeta(jump_size, alpha, beta)
    Ju_low = Ju_low*prod(dbeta(data_star[pos, times + 1], alpha, beta))
    
    likeli = calc_likeli_Mh(N, data, Nstar, data_star, alpha, beta, times, 
                            combinatorial = combinatorial, log_prob=F)
    if(label)  likeli = likeli + sum(log(prob_l[cat_star[pos]]))
    acceptance = likeli*Ju_upp/Ju_low
    
  } else if (Nstar < N & Nstar >= n){
    
    if(sampler == 1){
      pos = (Nstar+1):N
    } else if(sampler == 2){
      pos_positions = 1:N
      pos_index = sample(1:length(pos_positions), jump_size)
      pos = pos_positions[pos_index]
    } else if(sampler == 3){
      possible = which(!observed_ind)
      pos = possible[sample(1:length(possible), jump_size)]
      Ju_upp = prod(1/((Nstar+1) :N ))
      Ju_low = prod(1/(N-n - 0:(jump_size-1)))
    }
    
    if(all(!observed_ind[pos])){
      data_star = data[-pos, , drop = F]
      if(label) {
        cat_star = cat[-pos]
      }
      
      likeli = calc_likeli_Mh(N, data, Nstar, data_star, alpha, beta, times, 
                              combinatorial = combinatorial, log_prob=F)
      Ju_upp = Ju_upp*prod(dbeta(data[pos, times + 1], alpha, beta))
      if(label) likeli = likeli - sum(log(prob_l[cat[pos]]))
      acceptance = likeli*Ju_upp/Ju_low
    }
    
  }
  u = runif(1)
  if(u < acceptance){
    return(list(Nstar, data_star, cat_star))
  } else {
    return(list(N, data, cat))
  }
}