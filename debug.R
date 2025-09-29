####DATA GENERATION::
pp <- c(10,10,10);
p <- sum(pp)
s  <- c(1:5);
r <- 2;
#k <- 20;
eta <- 0.001;
#n = 45;
max_iter <- 15000;
p<-sum(pp)
n = 45;
##taking only one value of rho and lambda assuming we can parallellize
rho<-0.1
lambda <- 1e-4;
#lambda_values <- c(1e-8,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2, 0.1, 1,10,100,1000,1e+4,1e+5,1e+6,1e+7,1e+8,1e+9,1e+10,1e+11,1e+12)
#rho_val=c(1e-2,1e-1,1,1.5,2,10)
#N=c(45,1000,10000,50000,100000)
####DATA GENERATION
set.seed(2023)
n=1000000
p <- sum(pp)
#pp=plist[[j]];p=sum(pp);
#pp=plist[[j]];p=sum(pp);
pp1=pp[1];pp2=pp[2];pp3=pp[3]
u1 <- matrix(0, pp[1],r);
u2 <- matrix(0, pp[2],r);
u3 <- matrix(0, pp[3],r);
# Generate Sigma and Sigma0
Sigma = diag(sum(pp));
T1 = toeplitz(0.5^(0:(pp[1]-1)));
T2 = toeplitz(0.7^(0:(pp[2]-1)));
T3 = toeplitz(0.9^(0:(pp[3]-1)));
u1[s,1:r] <- matrix( rnorm(length(s)*r,mean=0,sd=1), length(s), r)
u1 <- u1 %*%(pracma::sqrtm(t(u1[s,1:r]) %*% T1[s,s] %*% u1[s,1:r])$Binv);
u2[s,1:r] = matrix(rnorm(length(s)*r,mean=0,sd=1), length(s), r)
u2 <- u2 %*%(pracma::sqrtm(t(u2[s,1:r]) %*% T2[s,s] %*% u2[s,1:r])$Binv);
u3[s,1:r] = matrix( rnorm(length(s)*r,mean=0,sd=1), length(s), r)
u3 <- u3 %*%(pracma::sqrtm(t(u3[s,1:r]) %*% T3[s,s] %*% u3[s,1:r])$Binv);
idx1 = 1:pp[1];
idx2 = (pp[1]+1):(pp[1]+pp[2]);
idx3 = (pp[1]+pp[2]+1):(pp[1]+pp[2]+pp[3]);
Sigma[idx1, idx1] = T1;
Sigma[idx2, idx2] = T2;
Sigma[idx3, idx3] = T3;
#Sigma[idx1, idx1] <- T1 %*% u1 %*% t(u1) %*% T1;
#Sigma[idx3, idx3] <- T3 %*% u3 %*% t(u3) %*% T3;
#Sigma[idx2, idx2] <- T2 %*% u2 %*% t(u2) %*% T2;
SigmaD = Sigma;
Sigma[idx1, idx2] <- T1 %*% u1 %*% t(u2) %*% T2;
Sigma[idx1, idx3] <- T1 %*% u1 %*% t(u3) %*% T3;
Sigma[idx2, idx3] <- T2 %*% u2 %*% t(u3) %*% T3;
Sigma = Sigma + t(Sigma) - SigmaD;
#Sigma = Sigma+diag(rep(0.1,sum(pp)))
Mask = matrix(0, sum(pp),sum(pp));
Mask[idx1,idx1] <- matrix(1,pp[1],pp[1]);
Mask[idx2,idx2] <- matrix(1,pp[2],pp[2]);
Mask[idx3,idx3] <- matrix(1,pp[3],pp[3]);
Sigma0 = Sigma * Mask;
#Sigma0 = Sigma0+diag(rep(0.1,length(pp)))
# Generate data for SGCA
X <-MASS::mvrnorm(n, rep(0, p) , Sigma)
X=scale(X, center = TRUE, scale = TRUE)
S <- cov(X)
sigma0hat <- S * Mask
C_star_star = solve(Sigma0) %*% Sigma %*% solve(Sigma0)
C_star_star == C_star

C_star_2 = pracma::sqrtm(Sigma0)$Binv %*% Sigma %*% pracma::sqrtm(Sigma0)$Binv 
heatmap(solve(Sigma0) %*% Sigma %*% solve(Sigma0), Rowv= NA, Colv =NA)
U_star = rbind(u1, u2,u3) 



heatmap(C_star, Rowv= NA, Colv =NA)
heatmap(Sigma0%*% C_star %*% Sigma0, Rowv= NA, Colv =NA)
Sigma_star = Sigma0%*% C_star %*% Sigma0
diag(Sigma_star)
### Sovle for C

X_list <- list(X[, 1:pp[1]],
               X[, (pp[[1]]+1):(pp[[1]] + pp[[2]])],
               X[, (pp[[1]]+pp[[2]]+1):(pp[[1]] + pp[[2]]+pp[[3]])])

comps <- .compute_S_and_S0_from_X(X_list, standardize = TRUE)
S     <- comps$S
S0    <- comps$S0
plist <- comps$plist
n     <- comps$n
sigs <- .build_sigma_pair(S, plist, S0)

  heatmap(fit$C, Rowv= NA, Colv =NA)

  heatmap(C_star_star, Rowv= NA, Colv =NA)
  
  
fit <- sgcar3(X_list, lambda = 0.0, r = 2, rho =1,
              penalty = "l1", penalize = "block" )


fit_df <- as.data.frame(fit$U_full) %>%
  mutate(row = row_number()) %>%
  pivot_longer(
    -row,
    names_to = "col",
    values_to = "value"
  ) %>%
  mutate(col = as.integer(gsub("V", "", col)))

# Plot with geom_tile
ggplot(fit_df, aes(x = col, y = row, fill = value)) +
  geom_tile() +
  #coord_equal() +
  scale_fill_gradient2(
    low = "red", mid = "grey80", high = "blue", midpoint = 0
  ) +
  theme_minimal() +
  labs(x = "Column", y = "Row", fill = "Value")



fit_df <- as.data.frame(U_star) %>%
  mutate(row = row_number()) %>%
  pivot_longer(
    -row,
    names_to = "col",
    values_to = "value"
  ) %>%
  mutate(col = as.integer(gsub("V", "", col)))

# Plot with geom_tile
ggplot(fit_df, aes(x = col, y = row, fill = value)) +
  geom_tile() +
  #coord_equal() +
  scale_fill_gradient2(
    low = "red", mid = "grey80", high = "blue", midpoint = 0
  ) +
  theme_minimal() +
  labs(x = "Column", y = "Row", fill = "Value")


fit  <- admm_sgca(sigs$Sigma, sigs$Sigma0, lambda = 0.0, r = 1, rho =1,
                  p_list = plist,
                  penalty = "l1")
p_all = sum(plist)
mask <- matrix(1, p_all, p_all)

  count = 0
  for (u in plist){
    mask[(count+1):(count+u), (count+1):(count+u)] <-0
    count = count + u
  }
  heatmap(fit$C, Rowv= NA, Colv =NA)

  test = fit$C
  test_df <- as.data.frame(test) %>%
    mutate(row = row_number()) %>%
    pivot_longer(
      -row,
      names_to = "col",
      values_to = "value"
    ) %>%
    mutate(col = as.integer(gsub("V", "", col)))
  
  # Plot with geom_tile
  ggplot(test_df, aes(x = col, y = row, fill = value)) +
    geom_tile() +
    coord_equal() +
    theme_minimal() +
    labs(x = "Column", y = "Row", fill = "Mask")
  
  #test = C_star_2 #* mask
  test = C_star_star #* mask
  test = C_star
  test_df <- as.data.frame(test) %>%
    mutate(row = row_number()) %>%
    pivot_longer(
      -row,
      names_to = "col",
      values_to = "value"
    ) %>%
    mutate(col = as.integer(gsub("V", "", col)))
  
  # Plot with geom_tile
  ggplot(test_df, aes(x = col, y = row, fill = value)) +
    geom_tile() +
    coord_equal() +
    theme_minimal() +
    labs(x = "Column", y = "Row", fill = "Mask")
  
  
  
  
  
test = fit$C * mask
heatmap(fit$C*mask, Rowv= NA, Colv =NA)
heatmap(C_star_star*mask, Rowv= NA, Colv =NA)
# Assume mask is a matrix
library(tidyverse)
mask_df <- as.data.frame(mask) %>%
  mutate(row = row_number()) %>%
  pivot_longer(
    -row,
    names_to = "col",
    values_to = "value"
  ) %>%
  mutate(col = as.integer(gsub("V", "", col)))

# Plot with geom_tile
ggplot(mask_df, aes(x = col, y = row, fill = factor(value))) +
  geom_tile(color = "grey90") +
  scale_fill_manual(values = c("0" = "white", "1" = "black")) +
  coord_equal() +
  theme_minimal() +
  labs(x = "Column", y = "Row", fill = "Mask")


sqrt_m_sigma = pracma::sqrtm(Sigma0)
result = svd(sqrt_m_sigma$Binv %*% Sigma %*% sqrt_m_sigma$Binv )
evalues <- result$d[1:r]
evectors <-result$u[,1:r]
a <- sqrt_m_sigma$Binv %*% matrix(evectors,ncol=r)
Sigma_hat <- S
Sigma_0 <- sigma0hat
#Sigma_0 <- matrix(0, p, p)
#Sigma_0[idx1, idx1]<-Sigma_hat[idx1, idx1]
#Sigma_0[idx2, idx2]<-Sigma_hat[idx2, idx2]
#Sigma_0[idx3, idx3]<-Sigma_hat[idx3, idx3]
ctemp=admm_solver(X,Sigma_hat, Sigma_0,n, 1e-4, rho = 0.1, tol = 1e-4, sparsity=1e-4, max_iter = 10000)
error=subdistance(ctemp$U[,1],a)