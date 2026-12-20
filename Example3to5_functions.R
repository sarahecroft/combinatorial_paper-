require(posterior)
require(extraDistr)
options(scipen = 999)
###############################################################################
#################################  Functions ##################################
###############################################################################


update_p_sep_i = function(N, x, alpha, beta, times, L = NULL, separated = TRUE){
  
  if(separated){
    if(is.null(L)){
      L = length(x)
    }
    for(ll in 1:L){
      max_ii = nrow(x[[ll]])
      for(ii in 1:max_ii){
        obs = sum(x[[ll]][ii, 1 + 1:times])
        
        x[[ll]][ii, times + 2] = rbeta(1, shape1 = obs + alpha, shape2 = times - obs + beta)
        
      } 
    }
  } else {
    for(ii in 1:N){
      obs = sum(x[ii, 1 + 1:times])
      x[ii, times + 2] = rbeta(1, shape1 = obs + alpha, shape2 = times - obs + beta) 
    }
  }
  
  return(x)
}

update_L = function(N, x, L, prob_l, times, missing = NULL){
  if(is.null(missing)){
    missing = rowSums(x[,1+1:times,drop=F])==0
  }
  nupdate = sum(missing)
  new_val = sample(1:L, nupdate, prob = prob_l, replace = T)
  x[missing,1] = new_val
  return(x)
}

update_missing_label_i = function(N, data, missing, times, L, prob_l, x_omega_L, 
                                  alpha, beta, combinatorial = 1, observed_only = T){
  
  obs_ind = rowSums(data[, 1 + 1:times, drop = FALSE]) > 0
  if(observed_only){
    missing_id_l = which(missing & obs_ind)
  } else {
    missing_id_l = which(missing)
  }
  n_miss = length(missing_id_l)
  if(n_miss == 0L || L <= 1L) return(list(data, missing))
  
  ## randomize scan order so update order does not depend on current labels
  if(n_miss > 1L){
    missing_id_l = sample(missing_id_l)
  }
  
  ## integer-encode (label, observation history) for O(1) lookup without string paste()
  pow2 = as.integer(2L^(seq_len(times) - 1L))
  H_all = as.integer(2L^times)
  omega_hist_code = as.integer(x_omega_L[, 2:(times + 1L), drop = FALSE] %*% pow2) + 1L
  omega_code = (as.integer(x_omega_L[, 1L]) - 1L) * H_all + omega_hist_code
  n_cases = nrow(x_omega_L)
  code_to_case = integer(L * H_all)
  code_to_case[omega_code] = seq_len(n_cases)
  
  data_hist_code = as.integer(data[, 2:(times + 1L), drop = FALSE] %*% pow2) + 1L
  data_labels = as.integer(data[, 1L])
  data_case = code_to_case[(data_labels - 1L) * H_all + data_hist_code]
  
  n_x_omega = tabulate(data_case, nbins = n_cases)
  N_l = tabulate(data_labels, nbins = L)
  U_l = tabulate(data_labels[!obs_ind], nbins = L)
  
  sum_pi = sum(prob_l)
  log_rem_pi = log(sum_pi - prob_l)
  
  for(ii in seq_len(n_miss)){
    current_id = missing_id_l[ii]
    current_val = as.integer(data[current_id, 1L])
    is_obs = obs_ind[current_id]
    
    if(L == 2L){
      proposed_val = 3L - current_val
    } else {
      prob_change = prob_l
      prob_change[current_val] = 0
      proposed_val = sample.int(L, 1L, prob = prob_change)
    }
    
    h_code = data_hist_code[current_id]
    match_case_old = code_to_case[(current_val - 1L) * H_all + h_code]
    match_case_new = code_to_case[(proposed_val - 1L) * H_all + h_code]
    
    n_old_group = n_x_omega[match_case_old]
    m_new = n_x_omega[match_case_new]
    
    ## exact log acceptance ratio (binomial and beta terms cancel identically)
    log_acc = log_rem_pi[current_val] - log_rem_pi[proposed_val] +
      log(m_new + 1L) - log(n_old_group)
    
    if(combinatorial == 1){
      log_acc = log_acc + log(N_l[proposed_val] + 1L) - log(N_l[current_val])
      if(!is_obs){
        log_acc = log_acc - log(U_l[proposed_val] + 1L) + log(U_l[current_val])
      }
    } else if(combinatorial == 2){
      if(!is_obs){
        log_acc = log_acc - log(U_l[proposed_val] + 1L) + log(U_l[current_val])
      }
    } else if(combinatorial == 3){
      if(is_obs){
        log_acc = log_acc - log(m_new + 1L) + log(n_old_group)
      }
    }
    ## combinatorial == 4: combinatorial difference is identically 0
    
    if(!is.nan(log_acc) && !is.na(log_acc) && (log_acc >= 0 || log(runif(1L)) < log_acc)){
      n_x_omega[match_case_old] = n_old_group - 1L
      base_val = if(match_case_new > 1L) sum(n_x_omega[seq_len(match_case_new - 1L)]) else 0L
      new_id = base_val + sample.int(m_new + 1L, 1L)
      n_x_omega[match_case_new] = m_new + 1L
      
      N_l[current_val] = N_l[current_val] - 1L
      N_l[proposed_val] = N_l[proposed_val] + 1L
      if(!is_obs){
        U_l[current_val] = U_l[current_val] - 1L
        U_l[proposed_val] = U_l[proposed_val] + 1L
      }
      
      ## move row current_id -> new_id only on acceptance
      row_val = data[current_id, ]
      row_val[1L] = proposed_val
      miss_val = missing[current_id]
      obs_val = obs_ind[current_id]
      if(new_id < current_id){
        idx_shift = new_id:(current_id - 1L)
        data[idx_shift + 1L, ] = data[idx_shift, , drop = FALSE]
        missing[idx_shift + 1L] = missing[idx_shift]
        obs_ind[idx_shift + 1L] = obs_ind[idx_shift]
        data_hist_code[idx_shift + 1L] = data_hist_code[idx_shift]
      } else if(new_id > current_id){
        idx_shift = (current_id + 1L):new_id
        data[idx_shift - 1L, ] = data[idx_shift, , drop = FALSE]
        missing[idx_shift - 1L] = missing[idx_shift]
        obs_ind[idx_shift - 1L] = obs_ind[idx_shift]
        data_hist_code[idx_shift - 1L] = data_hist_code[idx_shift]
      }
      data[new_id, ] = row_val
      missing[new_id] = miss_val
      obs_ind[new_id] = obs_val
      data_hist_code[new_id] = h_code
      
      ## adjust all other tracked ids
      other_idx = seq_len(n_miss) != ii
      adjust_old = other_idx & (missing_id_l > current_id)
      if(any(adjust_old)) missing_id_l[adjust_old] = missing_id_l[adjust_old] - 1L
      adjust_new = other_idx & (missing_id_l >= new_id)
      if(any(adjust_new)) missing_id_l[adjust_new] = missing_id_l[adjust_new] + 1L
      missing_id_l[ii] = new_id
    }
  }
  
  return(list(data, missing))
}

calc_likeli_Mh_sep = function(N, x, Nstar, xstar, alpha, beta, times, combinatorial = 1, 
                              log_prob=F, L = NULL, prob_l = NULL, label = F, 
                              x_omega_L = NULL, separated = TRUE){
  
  if(separated){
    x = do.call(rbind, x)
    xstar = do.call(rbind,xstar) 
  }
  
  obs_per = rowSums(x[, 2:(times+1)])
  obs_per_star = rowSums(xstar[, 2:(times+1)])
  
  p_i = x[, times + 2]
  p_istar = xstar[, times + 2]
  
  log_prior = log(N) - log(Nstar)
  
  likeli = log_prior + sum(log(p_istar^obs_per_star*(1-p_istar)^(times - obs_per_star))) -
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
    pop_labelstar = sapply(1:L, function(jj) sum(xstar[,1] == jj))
    pop_label = sapply(1:L, function(jj) sum(x[,1] == jj))
    
    pop_label_unobsstar = sapply(1:L, function(jj) sum(xstar[,1] == jj & obs_per_star == 0))
    pop_label_unobs = sapply(1:L, function(jj) sum(x[,1] == jj & obs_per == 0))
    
    likeli = likeli +
      sum(lfactorial(pop_labelstar) - lfactorial(pop_label)) -
      sum(lfactorial(pop_label_unobsstar) - lfactorial(pop_label_unobs))
  } else if (combinatorial == 2){
    pop_label_unobsstar = sapply(1:L, function(jj) sum(xstar[,1] == jj & obs_per_star == 0))
    pop_label_unobs = sapply(1:L, function(jj) sum(x[,1] == jj & obs_per == 0))
    
    likeli = likeli +
      (lfactorial(Nstar) - lfactorial(N)) -
      sum(lfactorial(pop_label_unobsstar) - lfactorial(pop_label_unobs))
  } else if (combinatorial == 3){
    nobs = sum(obs_per>0)
    nobs_star = sum(obs_per_star>0)
    x_omega_sub = x_omega_L[rowSums(x_omega_L[, 1 + 1:times, drop = F])>0, , drop=F]
    n_omega = sapply(1:nrow(x_omega_sub), function(rr){
      c_val = ncol(x_omega_sub)
      sum(rowSums(sapply(1:c_val, function(cc){
        x[, cc] == x_omega_sub[rr,cc]
      }))==c_val)
    })
    n_omega_star = sapply(1:nrow(x_omega_sub), function(rr){
      c_val = ncol(x_omega_sub)
      sum(rowSums(sapply(1:c_val, function(cc){
        xstar[, cc] == x_omega_sub[rr,cc]
      }))==c_val)
    })
    
    likeli = likeli +
      (lfactorial(Nstar) - lfactorial(N)) -
      (lfactorial(Nstar - nobs_star) - lfactorial(N - nobs)) -
      sum(lfactorial(n_omega_star) - lfactorial(n_omega))
  } else if (combinatorial %in% c(4, 5)){
    ## For N updates conditional on observed rows, combinatorial term 5 has the same N!/(N-n)! ratio as term 4
    x_omega = unique(x_omega_L[,-1,drop=F])
    n_omega = sapply(1:nrow(x_omega), function(rr){
      c_val = ncol(x_omega)
      sum(rowSums(sapply(1:c_val, function(cc){
        x[, 1+cc] == x_omega[rr,cc]
      }))==c_val)
    })
    n_omega_star = sapply(1:nrow(x_omega), function(rr){
      c_val = ncol(x_omega)
      sum(rowSums(sapply(1:c_val, function(cc){
        xstar[, 1+cc] == x_omega[rr,cc]
      }))==c_val)
    })
    
    likeli = likeli +
      (lfactorial(Nstar) - lfactorial(N)) -
      sum(lfactorial(n_omega_star) - lfactorial(n_omega))
  }
  
  if(log_prob){
    return(likeli)
  } else {
    return(exp(likeli))
  }
}

RJ_tail_sampler = function(N, n, data, alpha, beta, times, missing = NULL, sampler = 1, combinatorial = 1, label_est = F, pi= NULL, L = NULL, x_omega_L = NULL){
  
  up = rbinom(1, 1, 0.5)
  jump_size = extraDistr::rtpois(1, 3, 0)
  
  Nstar = N + jump_size*up - jump_size*(1-up)
  
  Ju_upp = 1
  Ju_low = 1
  
  observed_ind = rowSums(data[, 1+ 1:times, drop = F])>0
  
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
    if(!is.null(missing)){
      missing_star = vector("logical", Nstar)
      missing_star[-pos] = missing
      missing_star[pos] = TRUE
    }
    
    data_star[pos, times + 2] = rbeta(jump_size, alpha, beta)
    
    if(label_est){
      data_star[pos, 1] = sample(1:L, jump_size, prob = pi, replace = T)
      Ju_low = Ju_low*prod(pi[data_star[pos, 1]])
    }
    
    Ju_low = Ju_low*prod(dbeta(data_star[pos, times + 2], alpha, beta))
    
    likeli = calc_likeli_Mh_sep(N, data, Nstar, data_star, alpha, beta, times,
                                combinatorial = combinatorial, log_prob=F, label = label_est, 
                                prob_l = pi, L=L, x_omega_L = x_omega_L, separated = FALSE)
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
      if(!is.null(missing)){
        missing_star = missing[-pos]
      }
      
      if(label_est){
        Ju_upp = Ju_upp*prod(pi[data[pos, 1]])
      }
      
      likeli = calc_likeli_Mh_sep(N, data, Nstar, data_star, alpha, beta, times,
                                  combinatorial = combinatorial, log_prob=F, label = label_est, 
                                  prob_l = pi, L=L, x_omega_L = x_omega_L, separated = FALSE)
      Ju_upp = Ju_upp*prod(dbeta(data[pos, times + 2], alpha, beta))
      
      acceptance = likeli*Ju_upp/Ju_low
    }
    
  }
  u = runif(1)
  if(u < acceptance){
    if(!is.null(missing)){
      return(list(Nstar, data_star, missing_star))
    } else {
      return(list(Nstar, data_star))
    }
  } else {
    if(!is.null(missing)){
      return(list(N, data, missing))
    } else {
      return(list(N, data))
    }
  }
}


RJ_ordered_sep_sampler = function(N, n, data, alpha, beta, times, missing, sampler = 1, combinatorial = 1, pi= NULL, L = NULL, x_omega_L = NULL){
  
  up = rbinom(1, 1, 0.5)
  jump_size = extraDistr::rtpois(1, 3, 0)
  
  Nstar = N + jump_size*up - jump_size*(1-up)
  
  Ju_upp = 1
  Ju_low = 1
  
  cohort_change = sample(1:L, 1)
  cohort_size = sapply(1:L, function(ll) nrow(data[[ll]]))
  cohort_size_star = cohort_size
  cohort_size_star[cohort_change] = cohort_size[cohort_change] + jump_size*up - jump_size*(1-up)
  
  n_cohort_size = sapply(1:L, function(ll) sum(rowSums(data[[ll]][,1+1:times, drop=F])>0))
  
  unobserved_ind = rowSums(data[[cohort_change]][, 1+ 1:times])==0
  
  acceptance = 0
  if(Nstar > N){
    
    data_star = matrix(0, nrow = cohort_size_star[cohort_change], ncol = times+2)
    missing_star = vector("logical", cohort_size_star[cohort_change])
    if(sampler == 1){
      pos = (cohort_size[cohort_change]+1):cohort_size_star[cohort_change]
    } else if (sampler %in% c(2,3)){
      pos_positions = 1:cohort_size_star[cohort_change]
      pos_index = sample(1:length(pos_positions), jump_size)
      pos = pos_positions[pos_index]
      if(sampler==3){
        Ju_low = 1/prod((cohort_size_star[cohort_change]) :(cohort_size[cohort_change]+1) )
        Ju_upp = 1/prod((cohort_size_star-n_cohort_size)[cohort_change] - 0:(jump_size-1)) 
      }
    }
    data_star[-pos, ] = data[[cohort_change]]
    missing_star[-pos] = missing[[cohort_change]]
    missing_star[pos] = TRUE
    
    data_star[pos, times + 2] = rbeta(jump_size, alpha, beta)
    data_star[pos, 1] = cohort_change
    Ju_low = Ju_low*
      # prod(pi[data_star[pos, 1]])*
      prod(dbeta(data_star[pos, times + 2], alpha, beta))
    
    data_star_com = data
    data_star_com[[cohort_change]] = data_star
    likeli = calc_likeli_Mh_sep(N, data, Nstar, data_star_com, alpha, beta, times,
                                combinatorial = combinatorial, log_prob=F, label = T, prob_l = pi, L=L, x_omega_L = x_omega_L)
    
    acceptance = likeli*Ju_upp/Ju_low
    
  } else if (Nstar < N & cohort_size_star[cohort_change] >= n_cohort_size[cohort_change]){
    
    data_star = matrix(0, nrow = cohort_size_star[cohort_change], ncol = times+2)
    
    
    if(sampler == 1){
      pos =  (cohort_size_star[cohort_change]+1):cohort_size[cohort_change]
    } else if(sampler == 2){
      pos_positions = 1:cohort_size[cohort_change]
      pos_index = sample(1:length(pos_positions), jump_size)
      pos = pos_positions[pos_index]
    } else if(sampler == 3){
      possible = which(unobserved_ind)
      pos = possible[sample(1:length(possible), jump_size)]
      Ju_upp = prod(1/((cohort_size_star[cohort_change]+1) :cohort_size[cohort_change] ))
      Ju_low = prod(1/((cohort_size-n_cohort_size)[cohort_change] - 0:(jump_size-1)))
    }
    
    if(all(unobserved_ind[pos])){
      data_star = data[[cohort_change]][-pos, , drop = F]
      missing_star = missing[[cohort_change]][-pos]
      
      Ju_upp = Ju_upp*
        # prod(pi[data[pos, 1]])*
        prod(dbeta(data[[cohort_change]][pos, times + 2], alpha, beta))
      
      data_star_com = data
      data_star_com[[cohort_change]] = data_star
      likeli = calc_likeli_Mh_sep(N, data, Nstar, data_star_com, alpha, beta, times,
                                  combinatorial = combinatorial, log_prob=F, label = T, prob_l = pi, L=L, x_omega_L = x_omega_L)
      
      acceptance = likeli*Ju_upp/Ju_low
    }
    
  }
  u = runif(1)
  if(u < acceptance){
    data[[cohort_change]] = data_star
    missing[[cohort_change]] = missing_star
    return(list(Nstar, data, missing))
  } else {
    return(list(N, data, missing))
  }
}


## update sex function (Example 5, Scheme 2 )
update_missing_label = function(N, n, data, missing_omega_idx, n_omega_mis, n_com_omega_L,
                                L, prob_l, combinatorial = 1){
  log_pi_diff = log(prob_l[1]) - log(prob_l[2])
  N_f = sum(data[, 1] == 1L)
  N_m = N - N_f
  
  ## Metropolis-Hastings update of missing sex for each non-zero capture history omega
  for(cc in seq_along(n_omega_mis)){
    n_mis_cc = n_omega_mis[cc]
    if(n_mis_cc == 0) next
    
    ind = missing_omega_idx[[cc]]
    n_wf_mis = sum(data[ind, 1] == 1)
    n_wm_mis = n_mis_cc - n_wf_mis
    
    ## symmetric uniform proposal on {0, ..., n_omega_mis}
    n_wf_mis_star = sample.int(n_mis_cc + 1, 1) - 1
    if(n_wf_mis_star == n_wf_mis) next
    n_wm_mis_star = n_mis_cc - n_wf_mis_star
    delta = n_wf_mis_star - n_wf_mis
    
    ## log target ratio: sex model (capture likelihood and Beta prior on p cancel)
    log_acc = delta * log_pi_diff
    
    if(combinatorial == 1){
      x_wf = n_com_omega_L[cc, 1] + n_wf_mis
      x_wm = n_com_omega_L[cc, 2] + n_wm_mis
      x_wf_star = n_com_omega_L[cc, 1] + n_wf_mis_star
      x_wm_star = n_com_omega_L[cc, 2] + n_wm_mis_star
      log_acc = log_acc +
        (lfactorial(N_f + delta) + lfactorial(N_m - delta) - lfactorial(N_f) - lfactorial(N_m)) -
        (lfactorial(x_wf_star) + lfactorial(x_wm_star) - lfactorial(x_wf) - lfactorial(x_wm))
    } else if(combinatorial %in% c(2, 3)){
      x_wf = n_com_omega_L[cc, 1] + n_wf_mis
      x_wm = n_com_omega_L[cc, 2] + n_wm_mis
      x_wf_star = n_com_omega_L[cc, 1] + n_wf_mis_star
      x_wm_star = n_com_omega_L[cc, 2] + n_wm_mis_star
      log_acc = log_acc -
        (lfactorial(x_wf_star) + lfactorial(x_wm_star) - lfactorial(x_wf) - lfactorial(x_wm))
    } else if(combinatorial == 5){
      ## exact required combinatorial term for Scheme 2
      ## N! / ((N - n)! prod n_com_wf! n_mis_wf! prod n_com_wm! n_mis_wm!)
      log_acc = log_acc -
        (lfactorial(n_wf_mis_star) + lfactorial(n_wm_mis_star) - lfactorial(n_wf_mis) - lfactorial(n_wm_mis))
    }
    ## combinatorial == 4: combinatorial ratio is identically 0
    
    if(log_acc >= 0 || log(runif(1)) < log_acc){
      if(n_wf_mis_star == 0L){
        data[ind, 1] = 2
      } else {
        data[ind[seq_len(n_wf_mis_star)], 1] = 1
        if(n_wf_mis_star < n_mis_cc){
          data[ind[(n_wf_mis_star + 1):n_mis_cc], 1] = 2
        }
      }
      N_f = N_f + delta
      N_m = N_m - delta
    }
  }
  
  ## Gibbs update of sex for all unobserved individuals i in {n + 1, ..., N}
  if(N > n){
    data[(n + 1):N, 1] = sample.int(L, N - n, replace = TRUE, prob = prob_l)
  }
  
  return(data)
}


