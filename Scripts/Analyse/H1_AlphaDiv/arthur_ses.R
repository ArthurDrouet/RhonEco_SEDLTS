library(vegan)
library(tidyverse)
library(fundiversity)
library(doSNOW)
library(doRNG)
library(itertools)

setwd("./ad/")

sp_com2 <- read.csv("sample_x_taxa_fonctio.csv", header = TRUE, row.names = 1)
traits2 <- read.csv("taxa_x_traits_fonctio.csv", header = TRUE, row.names = 1)

# 3.3 Distance fonctionnelle
dist_traits <- vegdist(
  x = traits2,
  method = "altGower",
  na.rm = TRUE
)

sum_na_dist <- sum(is.na(dist_traits))
cat("Nombre de distances NA :", sum_na_dist, "\n")

if (sum_na_dist > 0) {
  
  dist_mat <- as.matrix(dist_traits)
  
  taxa_problem <- rownames(dist_mat)[
    rowSums(is.na(dist_mat)) > 0
  ]
  
  cat("Nombre de taxons problématiques retirés :", length(taxa_problem), "\n")
  print(taxa_problem)
  
  sp_com2 <- sp_com2[, !colnames(sp_com2) %in% taxa_problem, drop = FALSE]
  traits2 <- traits2[!rownames(traits2) %in% taxa_problem, , drop = FALSE]
  
  stopifnot(identical(colnames(sp_com2), rownames(traits2)))
  
  dist_traits <- vegdist(
    x = traits2,
    method = "altGower",
    na.rm = TRUE
  )
  
  sum_na_dist <- sum(is.na(dist_traits))
  cat("Nombre de distances NA après retrait :", sum_na_dist, "\n")
  
  if (sum_na_dist > 0) {
    stop("Il reste encore des distances NA après retrait des taxons problématiques.")
  }
}

# 3.4 PCoA de l'espace fonctionnel
pcoa_res <- ape::pcoa(dist_traits)

eig_table <- data.frame(
  Axis         = seq_len(length(pcoa_res$values$Relative_eig)),
  Relative_eig = pcoa_res$values$Relative_eig,
  Cumulative   = cumsum(pcoa_res$values$Relative_eig)
)

quality_pcoa_space <- function(dist_initial, axes, k_values = 2:7) {
  # Distance initiale
  x <- as.matrix(dist_initial)
  x_vec <- x[upper.tri(x)]
  
  res <- lapply(k_values, function(k) {
    
    if (k > ncol(axes)) return(NULL)
    # Distance dans l’espace PCoA
    y <- dist(axes[, 1:k, drop = FALSE])
    y <- as.matrix(y)
    y_vec <- y[upper.tri(y)]
    
    # mise à l'échelle comme dans Maire et al.
    y_scaled <- y_vec * max(x_vec, na.rm = TRUE) / max(y_vec, na.rm = TRUE)
    
    # calcul du mSD
    mSD <- mean((x_vec - y_scaled)^2, na.rm = TRUE)
    
    data.frame(
      k = k,
      mSD = mSD
    )
  })
  
  bind_rows(res)
}

quality_fd <- quality_pcoa_space(
  dist_initial = dist_traits,
  axes = pcoa_res$vectors,
  k_values = 2:min(10, ncol(pcoa_res$vectors))
)

k <- 4

traits_axes <- as.data.frame(pcoa_res$vectors[, 1:k, drop = FALSE])
traits_axes <- traits_axes[colnames(sp_com2), , drop = FALSE]


traits_m <-traits_axes %>% as.matrix()
sp_m <- sp_com2 %>% as.matrix()

fric <- fd_fric(traits = traits_m, sp_com = sp_m, stand = TRUE)
fdiv <- fd_fdiv(traits = traits_m, sp_com = sp_m)
feve <- fd_feve(traits = traits_m, sp_com = sp_m)
fdis <- fd_fdis(traits = traits_m, sp_com = sp_m)
raoq <- fd_raoq(traits = traits_m, sp_com = sp_m)


# passe par un cluster (tu peux réduire le nombre de coeurs pour adapter à on pc)
cl <- makeCluster(50)
registerDoSNOW(cl)

clusterExport(cl, c("traits_m", "sp_m"))

f1 <- foreach(i = isplitIndices(1e3, chunkSize = 20),  # chunkSize = le nombre de calculs par coeurs, ici 20 (1000/50)
              .packages = c("fundiversity")
) %dorng%
  {
    
    # pour ne pas être embêter avec les problèmes d'allocation mémoire
    options(future.globals.maxSize = 1.0 * 1e9) 
    # une liste pour stocker les résultats de chaque permutation
    res <- vector("list", length(i))
    # on prépare l'objet de sortie (en fait pas nécessaire on pourrait garder que mat)
    d1 <- data.frame(site = rownames(sp_m))
    # initie la boucle pour faire n iterations (20)
    for (j in 1:length(i)) {
      # matrice pour stocker les résultats
      mat <- matrix(numeric(), nrow(sp_m), 5)
      # on permute le tableau de traits
      # on pourrait ne modifier que le nom des lignes parce que les 
      # fonctions fd_xxx fonct correspondre les noms des lignes
      t_m <- traits_m[sample(nrow(traits_m)), ]
      # d'où la nécessité de cette ligne de commande, sinon tu as toujours le même résultat
      rownames(t_m) <- rownames(traits_m)
      mat[, 1] <- fd_fric(traits = t_m, sp_com = sp_m, stand = TRUE)[, 2] # fric
      mat[, 2] <- fd_fdiv(traits = t_m, sp_com = sp_m)[, 2] # fdiv
      mat[, 3] <- fd_feve(traits = t_m, sp_com = sp_m)[, 2] # feve
      mat[, 4] <- fd_fdis(traits = t_m, sp_com = sp_m)[, 2] # fdis
      mat[, 5] <- fd_raoq(traits = t_m, sp_com = sp_m)[, 2] # raoq
      colnames(mat) <- c("fric", "fdiv", "feve", "fids", "raoq")
      res[[j]] <- cbind(d1, mat)
    }
    # on passe les résultats dans un seul data.frame
    res2 <- do.call(rbind, res)
    # data.frame que l'on exporte (attention ligne très importante sinon pas de résultats)
    res2
  }
stopCluster(cl)

# on agrège les résultats de toutes les itérations
# data.frame de 242 * 1 000 lignes
f2 <- do.call(rbind, f1)


# calcul de la moyenne 
# avec coalescence ou dplyr on aurait pu faire un group_by sur les sites puis summary
f2su <- rowsum(f2[, -1], rep(1:242, 1000))
f2_m <- f2su/1e3

# centrage
f2_c <- mapply("-", f2[-1], f2_m)
# calcul de l'écart-type
f2_s <- sqrt(rowsum(f2_c^2, rep(1:242, 1000))/999)

# calcul fonctionnel sur les données observées
mat <- matrix(numeric(), nrow(sp_m), 5)
mat[, 1] <- fd_fric(traits = traits_m, sp_com = sp_m, stand = TRUE)[, 2] # fric
mat[, 2] <- fd_fdiv(traits = traits_m, sp_com = sp_m)[, 2] # fdiv
mat[, 3] <- fd_feve(traits = traits_m, sp_com = sp_m)[, 2] # feve
mat[, 4] <- fd_fdis(traits = traits_m, sp_com = sp_m)[, 2] # fdis
mat[, 5] <- fd_raoq(traits = traits_m, sp_com = sp_m)[, 2] # raoq
colnames(mat) <- c("fric", "fdiv", "feve", "fids", "raoq")

# ses = (obs-mu)/sd

# passsage en ses
fd_ses <- (mat-f2_m)/f2_s
fd_ses <- cbind(data.frame(site = rownames(sp_m)), fd_ses)

save(fd_ses, file = "fd_ses.Rdata")

