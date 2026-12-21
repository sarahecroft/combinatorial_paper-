require(posterior)
require(extraDistr)
options(scipen = 999)
###############################################################################
#################################  Functions ##################################
###############################################################################

## plotting helper for text overlay
place_label = function(dataset, column, pos, ess_vals, q2.5_vals, q97.5_vals, med_vals, maxmh,
                       tail_val = NULL, it_col = L + 3, label_type = NULL) {
  
  if (is.null(tail_val)) {
    tail_set = 1:nrow(dataset)
  } else {
    tail_set = which(dataset[, it_col] > (maxmh - tail_val))
  }
  
  ess_label <- bquote(ESS == .(ess_vals[pos]))
  
  if (is.null(label_type)) {
    med_label <- bquote(.(med_vals[pos]) * " (95% CI: (" * .(q2.5_vals[pos]) * ", " *
                          .(q97.5_vals[pos]) * "))")
  } else {
    lbl <- if (is.expression(label_type)) {
      if (length(label_type) > 1) label_type[[pos]] else label_type[[1]]
    } else if (is.character(label_type)) {
      str2lang(if (length(label_type) > 1) label_type[pos] else label_type)
    } else {
      label_type
    }
    
    med_label <- bquote(hat(.(lbl)) == .(med_vals[pos]) * " (95% CI: (" * .(q2.5_vals[pos]) * ", " *
                          .(q97.5_vals[pos]) * "))")
  }
  
  usr <- par("usr")
  
  ymax_trace <- max(dataset[tail_set, column])
  ymin_trace <- min(dataset[tail_set, column])
  
  space_top    <- usr[4] - ymax_trace
  space_bottom <- ymin_trace - usr[3]
  
  use_top <- space_top > space_bottom
  x0 <- usr[2] - 0.02 * diff(usr[1:2])
  dy <- strheight("M") * 1.2
  
  if (use_top) {
    y0 <- usr[4] - 0.02 * diff(usr[3:4])
    text(x0, y0 - 2 * dy, ess_label, adj = c(1, 1))
    text(x0, y0, med_label, adj = c(1, 1))
  } else {
    y0 <- usr[3] + 0.02 * diff(usr[3:4])
    text(x0, y0 + 1.5 * dy, ess_label, adj = c(1, 1))
    text(x0, y0 + 3.5 * dy, med_label, adj = c(1, 1))
  }
}

## simulate observations from population under the model
sim_pop_Mh = function(N, alpha, beta, times, L = NULL, prob_l = NULL){
  
  if(!is.null(L) & is.null(prob_l)) prob_l = rep(1/L, L)
  
  p_i = rbeta(N, alpha, beta)
  xdat = matrix(0, nrow = N, ncol = times)
  for(ii in 1:N){
    for(jj in 1:times){
      xdat[ii, jj] = rbinom(1, 1, p_i[ii])
    }
  }
  if(!is.null(L)){
    cat = sample(1:L, N, prob = prob_l, replace = T)
    return(list(xdat, p_i, cat))
  }
  return(list(xdat, p_i))
}

update_p_i = function(N, x, alpha, beta, times, known = NULL){
  
  if(is.null(known)){
    known = rep(F, N)
  }
  
  for(ii in 1:N){
    if(known[ii]) next
    obs = sum(x[ii, 1 + 1:times])
    
    x[ii, times + 2] = rbeta(1, shape1 = obs + alpha, shape2 = times - obs + beta)
    
  }
  return(x)
}


update_L = function(N, x, L, prob_l, times, partially_observed = TRUE){
  
  if(partially_observed){
    for(ii in 1:N){
      if(sum(x[ii, 1+1:times]) > 0) next
      x[ii, 1] = sample(1:L, 1, prob = prob_l)
    } 
  } else {
    x[,1] = sample(1:L, N, prob = prob_l, replace = T)
  }
  return(x)
}

## combinatorial = 1 uses data model from King and Brooks (2008), 
## otherwise no combinatorial term
calc_likeli_Mh = function(N, n, x, Nstar, xstar, alpha, beta, times, combinatorial = 1, 
                              log_prob=F, L = NULL, prob_l = NULL, label = F){
  
  obs_per = rowSums(x[, 2:(times+1), drop = F])
  obs_per_star = rowSums(xstar[, 2:(times+1)])
  
  p_i = x[, times + 2]
  p_istar = xstar[, times + 2]
  
  prior_ratio = log(N) - log(Nstar)
  
  likeli = sum(log(p_istar^obs_per_star*(1-p_istar)^(times - obs_per_star))) -
    sum(log(p_i^obs_per*(1-p_i)^(times - obs_per))) +
    sum(dbeta(p_istar, alpha, beta, log = T)) - 
    sum(dbeta(p_i, alpha, beta, log = T)) 
  
  if(label) {
    pop_labelstar = sapply(1:L, function(jj) sum(xstar[,1] == jj))
    pop_label = sapply(1:L, function(jj) sum(x[,1] == jj))
    
    likeli = likeli + 
      sum(log(prob_l^(pop_labelstar-pop_label)))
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
  } 
  likeli = likeli + prior_ratio
  if(log_prob){
    return(likeli)
  } else {
    return(exp(likeli))
  }
}

## function to update N
## sampler = 1 for Student A, 
## sampler = 2 for Student B, 
## sampler = 3 modified student B excluding observed
RJ_tail_sampler = function(N, n, data, alpha, beta, times, sampler = 1, combinatorial = 1, 
                           label_est = F, pi= NULL, L = NULL){
  
  up = rbinom(1, 1, 0.5)
  jump_size = extraDistr::rtpois(1, 3, 0)
  
  Nstar = N + jump_size*up - jump_size*(1-up)
  
  Ju_upp = 1
  Ju_low = 1
  
  observed_ind = rowSums(data[, 1+ 1:times])>0
  
  acceptance = 0
  if(Nstar > N){
    data_star = matrix(0, nrow = Nstar, ncol = times+2)
    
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
    
    data_star[pos, times + 2] = rbeta(jump_size, alpha, beta)
    
    if(label_est){
      data_star[pos, 1] = sample(1:L, jump_size, prob = pi, replace = T)
      Ju_low = Ju_low*prod(pi[data_star[pos, 1]])
    }
    
    Ju_low = Ju_low*prod(dbeta(data_star[pos, times + 2], alpha, beta))
    
    likeli = calc_likeli_Mh(N, n, data, Nstar, data_star, alpha, beta, times,
                                combinatorial = combinatorial, log_prob=F, label = label_est, prob_l = pi, L=L)
    
    acceptance = likeli*Ju_upp/Ju_low
    
  } else if (Nstar < N & Nstar >= n){
    data_star = matrix(0, nrow = Nstar, ncol = times+2)
  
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
      
      if(label_est){
        Ju_upp = Ju_upp*prod(pi[data[pos, 1]])
      }
      
      likeli = calc_likeli_Mh(N, n, data, Nstar, data_star, alpha, beta, times,
                                  combinatorial = combinatorial, log_prob=F, label = label_est, prob_l = pi, L=L)
      Ju_upp = Ju_upp*prod(dbeta(data[pos, times + 2], alpha, beta))
      
      acceptance = likeli*Ju_upp/Ju_low
    }
    
  }
  u = runif(1)
  if(u < acceptance){
    return(list(Nstar, data_star))
  } else {
    return(list(N, data))
  }
}



