setwd("C:/Users/Bernardo Aroca/OneDrive/Escritorio/tesis")

library(extrafrail)
library(survival)
library(dplyr)
library(peakRAM)
library(statmod) 
library(writexl) 
library(frailtypack)
library(parfm)

########################################
# Función de simulación 
#######################################
simular_datos_fragilidad <- function(n_pacientes_vec, dist_fragilidad, theta, lambda_w, rho_w, beta_cov1, beta_cov2, tasa_censura_objetivo) {
  n_clinicas <- length(n_pacientes_vec)
  
  if (dist_fragilidad == "gamma") {
    Z_clinicas <- rgamma(n_clinicas, shape = 1/theta, rate = 1/theta)
  } else if (dist_fragilidad == "WL") {
    Z_clinicas <- rWL(n_clinicas, theta = theta) 
  } else if (dist_fragilidad == "BS") {
    phi_theta <- (1 + sqrt(3 * theta + 1) - theta) / theta
    alpha_bs <- sqrt(2 / phi_theta)
    beta_bs <- phi_theta / (phi_theta + 1)
    Z_norm <- rnorm(n_clinicas)
    Z_clinicas <- beta_bs * (0.5 * alpha_bs * Z_norm + sqrt((0.5 * alpha_bs * Z_norm)^2 + 1))^2
  } else if (dist_fragilidad == "IG") {
    Z_clinicas <- statmod::rinvgauss(n_clinicas, mean = 1, shape = 1/theta)
  } else { stop("Distribución no soportada.") }
  
  Z_pacientes <- rep(Z_clinicas, times = n_pacientes_vec)
  id_clinica <- rep(1:n_clinicas, times = n_pacientes_vec)
  total_pacientes <- sum(n_pacientes_vec)
  
  X1 <- rnorm(total_pacientes, mean = 0, sd = 1)        
  X2 <- rbinom(total_pacientes, size = 1, prob = 0.5)   
  
  U <- runif(total_pacientes)
  tiempo_falla <- (-log(U) / (Z_pacientes * lambda_w * exp(X1 * beta_cov1 + X2 * beta_cov2)))^(1/rho_w)
  
  ################################################
  # Resolución numérica de censura individual
  ####################################################
  eta_vec <- (Z_pacientes * lambda_w * exp(X1 * beta_cov1 + X2 * beta_cov2))^(-1/rho_w)
  
  lambda_c_vec <- sapply(1:total_pacientes, function(j) {
    eta_j <- eta_vec[j]
    
    f_obj_indiv <- function(lc) {
      integrand <- function(t) {
        (1 - exp(-lc * t)) * dweibull(t, shape = rho_w, scale = eta_j)
      }
      res <- tryCatch(integrate(integrand, lower = 0, upper = Inf)$value, error = function(e) NA)
      if(is.na(res)) return(100) 
      return(res - tasa_censura_objetivo)
    }
    
    tryCatch({
      uniroot(f_obj_indiv, lower = 1e-8, upper = 100)$root
    }, error = function(e) {
      0.05 
    })
  })
  ##
  tiempo_censura <- rexp(total_pacientes, rate = lambda_c_vec) 
  tiempo_observado <- pmin(tiempo_falla, tiempo_censura)
  evento <- ifelse(tiempo_falla <= tiempo_censura, 1, 0)
  
  datos_simulados <- data.frame(
    CLINICA = as.factor(id_clinica),
    Fragilidad_Z = Z_pacientes,
    Covariable_X1 = X1,
    Covariable_X2 = X2,
    Tiempo = tiempo_observado,
    Evento = evento
  )
  return(datos_simulados)
}

########################################################
# Parámetros, 8 Escenarios Paramétricos y Clústeres
########################################################
N_simulaciones <- 1000
tasas_censura <- c(0.01, 0.05, 0.20) 

# Definición de los 8 casos exigidos
betas_opciones <- list(c(0.8, -0.5), c(-0.7, 0.9))
weibull_opciones <- list(c(0.1, 1.2), c(0.05, 1.5))
thetas_opciones <- c(0.5, 1.0)

grid_parametros <- expand.grid(
  id_beta = 1:2,
  theta = thetas_opciones,
  id_weibull = 1:2
)

escenario_1_base <- c(rep(22, 4), rep(20, 10), rep(19, 10), rep(18, 10), rep(17, 6), rep(15, 6))
escenario_2_doble_pac <- escenario_1_base * 2
escenario_3_doble_cli <- c(escenario_1_base, escenario_1_base)

lista_escenarios <- list(
  "Escenario 1 (Base)" = escenario_1_base,
  "Escenario 2 (Doble Pacientes)" = escenario_2_doble_pac,
  "Escenario 3 (Doble Clinicas)" = escenario_3_doble_cli
)

# Funcion auxiliar para calcular metricas
calcular_metricas <- function(est, se_est, valor_real, Nc) {
  bias <- mean(est) - valor_real
  ecm <- mean((est - valor_real)^2)
  se_empirico <- ifelse(Nc > 1, sd(est), 0) 
  
  if(any(is.na(se_est))) {
    pc <- NA
  } else {
    lim_inf <- est - 1.96 * se_est
    lim_sup <- est + 1.96 * se_est
    pc <- mean(valor_real >= lim_inf & valor_real <= lim_sup) * 100
  }
  return(c(Bias = bias, SE = se_empirico, ECM = ecm, PC = pc))
}

###################################
# 1. BUCLE EXTRAFRAIL
###################################

resultados_extrafrail <- data.frame()

for (caso in 1:nrow(grid_parametros)) {
  
  beta1_real <- betas_opciones[[grid_parametros$id_beta[caso]]][1]
  beta2_real <- betas_opciones[[grid_parametros$id_beta[caso]]][2]
  theta_real <- grid_parametros$theta[caso]
  lambda_real <- weibull_opciones[[grid_parametros$id_weibull[caso]]][1]
  rho_real <- weibull_opciones[[grid_parametros$id_weibull[caso]]][2]
  
  cat(sprintf("\n=======================================================\n"))
  cat(sprintf(" EXTRAFRAIL | CASO %d DE 8 | (B1=%.1f, B2=%.1f, Th=%.1f, L=%.2f, p=%.1f) \n", 
              caso, beta1_real, beta2_real, theta_real, lambda_real, rho_real))
  cat(sprintf("=======================================================\n"))
  
  for (nombre_escenario in names(lista_escenarios)) {
    tam_actuales <- lista_escenarios[[nombre_escenario]]
    cat(sprintf("\n*** %s | EXTRAFRAIL ***\n", toupper(nombre_escenario)))
    
    modelos_a_evaluar <- c("gamma", "IG", "WL", "BS")
    
    for (modelo in modelos_a_evaluar) {
      cat(sprintf("\n-> Modelo: %s\n", toupper(modelo)))
      
      for(tc in tasas_censura) {
        est_beta1 <- numeric(N_simulaciones); se_beta1 <- numeric(N_simulaciones)
        est_beta2 <- numeric(N_simulaciones); se_beta2 <- numeric(N_simulaciones)
        est_theta <- numeric(N_simulaciones); se_theta <- numeric(N_simulaciones)
        t_ejec <- numeric(N_simulaciones); mem_uso <- numeric(N_simulaciones)
        
        set.seed(2026) 
        
        for (i in 1:N_simulaciones) {
          datos_sim <- simular_datos_fragilidad(tam_actuales, modelo, theta_real, lambda_real, rho_real, beta1_real, beta2_real, tc)
          datos_sim$CLINICA <- as.numeric(as.character(datos_sim$CLINICA))
          
          ajuste_seguro <- NULL
          medicion <- peakRAM({
            temp <- tryCatch({ 
              frailty.fit(Surv(Tiempo, Evento) ~ Covariable_X1 + Covariable_X2 + cluster(CLINICA), 
                          dist.frail = modelo, dist = "weibull", data = datos_sim) 
            }, error = function(e) NULL)
            ajuste_seguro <<- temp 
          })
          
          if (!is.null(ajuste_seguro) && length(ajuste_seguro$coefficients) >= 5) { 
            coefs <- ajuste_seguro$coefficients
            err_est <- if(!is.null(ajuste_seguro$se)) ajuste_seguro$se else if(!is.null(ajuste_seguro$var)) sqrt(diag(ajuste_seguro$var)) else rep(NA, length(coefs))
            
            est_beta1[i] <- coefs[1]; se_beta1[i] <- err_est[1]
            est_beta2[i] <- coefs[2]; se_beta2[i] <- err_est[2]
            est_theta[i] <- coefs[5]; se_theta[i] <- err_est[5]
            t_ejec[i] <- medicion$Elapsed_Time_sec; mem_uso[i] <- medicion$Peak_RAM_Used_MiB
          } else { 
            est_beta1[i] <- NA; se_beta1[i] <- NA
            est_beta2[i] <- NA; se_beta2[i] <- NA
            est_theta[i] <- NA; se_theta[i] <- NA
            t_ejec[i] <- NA; mem_uso[i] <- NA 
          }
        }
        
        validos <- !is.na(est_theta)
        Nc <- sum(validos)
        TC <- (Nc / N_simulaciones) * 100
        
        if (Nc > 0) {
          m_b1 <- calcular_metricas(est_beta1[validos], se_beta1[validos], beta1_real, Nc)
          m_b2 <- calcular_metricas(est_beta2[validos], se_beta2[validos], beta2_real, Nc)
          m_th <- calcular_metricas(est_theta[validos], se_theta[validos], theta_real, Nc)
          
          cat(sprintf("  Cen: %.2f | Conv: %3.1f%% | T/iter: %.3fs | Mem: %.2fMB\n", tc, TC, mean(t_ejec[validos]), mean(mem_uso[validos])))
          
          nueva_fila <- data.frame(
            Caso = caso, Escenario = nombre_escenario, Paquete = "extrafrail", Modelo = modelo, Censura = tc,
            Beta1_True = beta1_real, Beta2_True = beta2_real, Theta_True = theta_real, Lambda_True = lambda_real, Rho_True = rho_real,
            Convergencia_Pct = TC, Tiempo_Segundos = mean(t_ejec[validos]), Memoria_MB = mean(mem_uso[validos]),
            Beta1_Bias = m_b1[1], Beta1_SE = m_b1[2], Beta1_ECM = m_b1[3], Beta1_PC = m_b1[4],
            Beta2_Bias = m_b2[1], Beta2_SE = m_b2[2], Beta2_ECM = m_b2[3], Beta2_PC = m_b2[4],
            Theta_Bias = m_th[1], Theta_SE = m_th[2], Theta_ECM = m_th[3], Theta_PC = m_th[4]
          )
        } else {
          cat(sprintf("  Cen: %.2f | Conv: 0.0%% | El modelo no convergió.\n", tc))
          nueva_fila <- data.frame(
            Caso = caso, Escenario = nombre_escenario, Paquete = "extrafrail", Modelo = modelo, Censura = tc,
            Beta1_True = beta1_real, Beta2_True = beta2_real, Theta_True = theta_real, Lambda_True = lambda_real, Rho_True = rho_real,
            Convergencia_Pct = 0, Tiempo_Segundos = NA, Memoria_MB = NA,
            Beta1_Bias = NA, Beta1_SE = NA, Beta1_ECM = NA, Beta1_PC = NA,
            Beta2_Bias = NA, Beta2_SE = NA, Beta2_ECM = NA, Beta2_PC = NA,
            Theta_Bias = NA, Theta_SE = NA, Theta_ECM = NA, Theta_PC = NA
          )
        }
        resultados_extrafrail <- rbind(resultados_extrafrail, nueva_fila)
      }
    }
  }
}

write_xlsx(resultados_extrafrail, "Resultados_Extrafrail_8Casos.xlsx")

###########################################################################
# Función de datos extras en extrafrail para modelos "IG" y "Gamma" 
##########################################################################

modelos_a_evaluar <- c("gamma", "IG")

betas_opciones <- list(c(0.8, -0.5), c(-0.7, 0.9))
weibull_opciones <- list(c(0.1, 1.2), c(0.05, 1.5))
thetas_opciones <- c(0.5, 1.0)

grid_parametros <- expand.grid(
  id_beta = 1:2,
  theta = thetas_opciones,
  id_weibull = 1:2
)

escenario_1_base <- c(rep(22, 4), rep(20, 10), rep(19, 10), rep(18, 10), rep(17, 6), rep(15, 6))
escenario_2_doble_pac <- escenario_1_base * 2
escenario_3_doble_cli <- c(escenario_1_base, escenario_1_base)

lista_escenarios <- list(
  "Escenario 1 (Base)" = escenario_1_base,
  "Escenario 2 (Doble Pacientes)" = escenario_2_doble_pac,
  "Escenario 3 (Doble Clinicas)" = escenario_3_doble_cli
)

calcular_metricas <- function(est, se_est, valor_real, Nc, es_theta = FALSE) {
  bias <- mean(est) - valor_real
  bias_med <- median(est) - valor_real
  se_empirico <- ifelse(Nc > 1, sd(est), 0)
  ee_prom <- if(all(is.na(se_est))) NA else mean(se_est, na.rm = TRUE)
  ecm <- mean((est - valor_real)^2)
  
  if(all(is.na(se_est))) {
    pc <- NA
    pc_log <- NA
  } else {
    lim_inf <- est - 1.96 * se_est
    lim_sup <- est + 1.96 * se_est
    pc <- mean(valor_real >= lim_inf & valor_real <= lim_sup, na.rm = TRUE) * 100
    
    if(es_theta) {
      valid_log <- !is.na(se_est) & (est > 0)
      if(any(valid_log)) {
        se_log <- se_est[valid_log] / est[valid_log]
        l_inf <- exp(log(est[valid_log]) - 1.96 * se_log)
        l_sup <- exp(log(est[valid_log]) + 1.96 * se_log)
        pc_log <- mean(valor_real >= l_inf & valor_real <= l_sup) * 100
      } else {
        pc_log <- NA
      }
    } else {
      pc_log <- NA
    }
  }
  return(c(Bias = bias, Bias_Med = bias_med, SE = se_empirico, EE = ee_prom, ECM = ecm, PC = pc, PC_Log = pc_log))
}

parallel::clusterExport(cl, varlist = c("simular_datos_fragilidad"))

resultados_extrafrail <- data.frame()

for (caso in 1:nrow(grid_parametros)) {
  
  beta1_real <- betas_opciones[[grid_parametros$id_beta[caso]]][1]
  beta2_real <- betas_opciones[[grid_parametros$id_beta[caso]]][2]
  theta_real <- grid_parametros$theta[caso]
  lambda_real <- weibull_opciones[[grid_parametros$id_weibull[caso]]][1]
  rho_real <- weibull_opciones[[grid_parametros$id_weibull[caso]]][2]
  
  cat(sprintf("\n=======================================================\n"))
  cat(sprintf(" EXTRAFRAIL | CASO %d DE 8 | (B1=%.1f, B2=%.1f, Th=%.1f, L=%.2f, p=%.1f) \n",
              caso, beta1_real, beta2_real, theta_real, lambda_real, rho_real))
  cat(sprintf("=======================================================\n"))
  
  for (nombre_escenario in names(lista_escenarios)) {
    tam_actuales <- lista_escenarios[[nombre_escenario]]
    cat(sprintf("\n*** %s | EXTRAFRAIL ***\n", toupper(nombre_escenario)))
    
    for (modelo in modelos_a_evaluar) {
      cat(sprintf("\n-> Modelo: %s\n", toupper(modelo)))
      
      for(tc in tasas_censura) {
        parallel::clusterSetRNGStream(cl, iseed = 2026 + caso * 100 + round(tc * 100))
        parallel::clusterExport(
          cl,
          varlist = c("tam_actuales", "modelo", "theta_real", "lambda_real", "rho_real", "beta1_real", "beta2_real", "tc"),
          envir = environment()
        )
        
        res_lista <- parallel::parLapply(cl, 1:N_simulaciones, function(i) {
          datos_sim <- simular_datos_fragilidad(tam_actuales, modelo, theta_real, lambda_real, rho_real, beta1_real, beta2_real, tc)
          
          ajuste_seguro <- NULL
          medicion <- peakRAM({
            ajuste_seguro <- tryCatch(
              do.call(frailty.fit, list(
                formula = Surv(Tiempo, Evento) ~ Covariable_X1 + Covariable_X2 + cluster(CLINICA),
                dist.frail = modelo,
                dist = "weibull",
                data = datos_sim
              )),
              error = function(e) NULL
            )
          })
          
          if (!is.null(ajuste_seguro) && length(ajuste_seguro$coefficients) >= 5) {
            coefs <- ajuste_seguro$coefficients
            err_est <- if(!is.null(ajuste_seguro$se)) ajuste_seguro$se else if(!is.null(ajuste_seguro$var)) sqrt(diag(ajuste_seguro$var)) else rep(NA, length(coefs))
            c(coefs[1], err_est[1], coefs[2], err_est[2], coefs[5], err_est[5], medicion$Elapsed_Time_sec, medicion$Peak_RAM_Used_MiB)
          } else {
            rep(NA_real_, 8)
          }
        })
        
        mat <- do.call(rbind, res_lista)
        est_beta1 <- mat[, 1]; se_beta1 <- mat[, 2]
        est_beta2 <- mat[, 3]; se_beta2 <- mat[, 4]
        est_theta <- mat[, 5]; se_theta <- mat[, 6]
        t_ejec <- mat[, 7]; mem_uso <- mat[, 8]
        
        validos <- !is.na(est_theta)
        Nc <- sum(validos)
        TC <- (Nc / N_simulaciones) * 100
        
        if (Nc > 0) {
          m_b1 <- calcular_metricas(est_beta1[validos], se_beta1[validos], beta1_real, Nc, FALSE)
          m_b2 <- calcular_metricas(est_beta2[validos], se_beta2[validos], beta2_real, Nc, FALSE)
          m_th <- calcular_metricas(est_theta[validos], se_theta[validos], theta_real, Nc, TRUE)
          
          cat(sprintf("  Cen: %.2f | Conv: %3.1f%% | T.Med: %.3fs | Mem: %.2fMB\n",
                      tc, TC, median(t_ejec[validos]), max(mem_uso[validos])))
          
          nueva_fila <- data.frame(
            Caso = caso, Escenario = nombre_escenario, Paquete = "extrafrail", Modelo = modelo, Censura = tc,
            Beta1_True = beta1_real, Beta2_True = beta2_real, Theta_True = theta_real, Lambda_True = lambda_real, Rho_True = rho_real,
            Convergencia_Pct = TC, Tiempo_Segundos = median(t_ejec[validos]), Memoria_MB = max(mem_uso[validos]),
            Beta1_Bias = m_b1[1], Beta1_Bias_Med = m_b1[2], Beta1_SE = m_b1[3], Beta1_EE = m_b1[4], Beta1_ECM = m_b1[5], Beta1_PC = m_b1[6],
            Beta2_Bias = m_b2[1], Beta2_Bias_Med = m_b2[2], Beta2_SE = m_b2[3], Beta2_EE = m_b2[4], Beta2_ECM = m_b2[5], Beta2_PC = m_b2[6],
            Theta_Bias = m_th[1], Theta_Bias_Med = m_th[2], Theta_SE = m_th[3], Theta_EE = m_th[4], Theta_ECM = m_th[5], Theta_PC = m_th[6], Theta_PC_Log = m_th[7]
          )
        } else {
          cat(sprintf("  Cen: %.2f | Conv: 0.0%% | El modelo no convergió.\n", tc))
          nueva_fila <- data.frame(
            Caso = caso, Escenario = nombre_escenario, Paquete = "extrafrail", Modelo = modelo, Censura = tc,
            Beta1_True = beta1_real, Beta2_True = beta2_real, Theta_True = theta_real, Lambda_True = lambda_real, Rho_True = rho_real,
            Convergencia_Pct = 0, Tiempo_Segundos = NA, Memoria_MB = NA,
            Beta1_Bias = NA, Beta1_Bias_Med = NA, Beta1_SE = NA, Beta1_EE = NA, Beta1_ECM = NA, Beta1_PC = NA,
            Beta2_Bias = NA, Beta2_Bias_Med = NA, Beta2_SE = NA, Beta2_EE = NA, Beta2_ECM = NA, Beta2_PC = NA,
            Theta_Bias = NA, Theta_Bias_Med = NA, Theta_SE = NA, Theta_EE = NA, Theta_ECM = NA, Theta_PC = NA, Theta_PC_Log = NA
          )
        }
        resultados_extrafrail <- rbind(resultados_extrafrail, nueva_fila)
      }
    }
  }
  
  write_xlsx(resultados_extrafrail, "Resultados_Extrafrail_G_IG_Oficial.xlsx")
}

#NOTA: Estos datos fueron puestos junto con el original (Resultados_Extrafrail_8Casos.xlsx)
###############################
# 2. BUCLE PARFM
###############################
library(survival)
library(parfm)
library(peakRAM)
library(writexl)

resultados_crudos_parfm <- data.frame()
resultados_agregados_parfm <- data.frame()

for (caso in 1:nrow(grid_parametros)) {
  
  beta1_real <- betas_opciones[[grid_parametros$id_beta[caso]]][1]
  beta2_real <- betas_opciones[[grid_parametros$id_beta[caso]]][2]
  theta_real <- grid_parametros$theta[caso]
  lambda_real <- weibull_opciones[[grid_parametros$id_weibull[caso]]][1]
  rho_real <- weibull_opciones[[grid_parametros$id_weibull[caso]]][2]
  
  cat(sprintf("\n=======================================================\n"))
  cat(sprintf(" PARFM | CASO %d DE 8 | (B1=%.1f, B2=%.1f, Th=%.1f, L=%.2f, p=%.1f) \n", 
              caso, beta1_real, beta2_real, theta_real, lambda_real, rho_real))
  cat(sprintf("=======================================================\n"))
  
  for (nombre_escenario in names(lista_escenarios)) {
    tam_actuales <- lista_escenarios[[nombre_escenario]]
    configuraciones_comp <- list(
      list(pkg = "parfm", modelo = "gamma"),
      list(pkg = "parfm", modelo = "ingau") 
    )
    
    for (config in configuraciones_comp) {
      modelo <- config$modelo
      cat(sprintf("\n-> Escenario: %s | Modelo: %s\n", nombre_escenario, toupper(modelo)))
      
      for(tc in tasas_censura) {
        set.seed(2026) 
        
        for (i in 1:N_simulaciones) {
          dist_gen <- ifelse(modelo == "ingau", "IG", "gamma")
          datos_sim <- simular_datos_fragilidad(tam_actuales, dist_gen, theta_real, lambda_real, rho_real, beta1_real, beta2_real, tc)
          datos_sim$CLINICA <- as.numeric(as.character(datos_sim$CLINICA))
          
          ajuste_seguro <- NULL
          medicion <- peakRAM({
            temp <- tryCatch({ 
              parfm(Surv(Tiempo, Evento) ~ Covariable_X1 + Covariable_X2, 
                    cluster = "CLINICA", data = datos_sim, dist = "weibull", frailty = modelo) 
            }, error = function(e) NULL)
            ajuste_seguro <<- temp 
          })
          
          t_ejecucion <- round(medicion$Elapsed_Time_sec, 4)
          ram_uso <- round(medicion$Peak_RAM_Used_MiB, 4)
          
          est_b1 <- tryCatch(ajuste_seguro["Covariable_X1", "ESTIMATE"], error = function(e) NA)
          se_b1  <- tryCatch(ajuste_seguro["Covariable_X1", "SE"], error = function(e) NA)
          est_b2 <- tryCatch(ajuste_seguro["Covariable_X2", "ESTIMATE"], error = function(e) NA)
          se_b2  <- tryCatch(ajuste_seguro["Covariable_X2", "SE"], error = function(e) NA)
          est_th <- tryCatch(ajuste_seguro["theta", "ESTIMATE"], error = function(e) NA)
          se_th  <- tryCatch(ajuste_seguro["theta", "SE"], error = function(e) NA)
          
          es_valido <- !is.null(ajuste_seguro) && !inherits(ajuste_seguro, "try-error") &&
            !is.na(est_th) && !is.na(se_th) && !is.na(est_b1) && !is.na(se_b1) && !is.na(est_b2) && !is.na(se_b2) &&
            is.finite(est_th) && is.finite(se_th) && is.finite(est_b1) && is.finite(se_b1) && is.finite(est_b2) && is.finite(se_b2) &&
            se_th > 0 && se_b1 > 0 && se_b2 > 0 &&
            est_th > 0 && est_th <= 10000 &&
            abs(est_b1) <= 100 && abs(est_b2) <= 100
          
          if (es_valido) {
            b1_cov <- ifelse((est_b1 - 1.96 * se_b1) <= beta1_real & (est_b1 + 1.96 * se_b1) >= beta1_real, 1, 0)
            b2_cov <- ifelse((est_b2 - 1.96 * se_b2) <= beta2_real & (est_b2 + 1.96 * se_b2) >= beta2_real, 1, 0)
            
            
            lim_inf_th <- exp(log(est_th) - 1.96 * (se_th / est_th))
            lim_sup_th <- exp(log(est_th) + 1.96 * (se_th / est_th))
            th_cov_log <- ifelse(lim_inf_th <= theta_real & lim_sup_th >= theta_real, 1, 0)
            
            resultados_crudos_parfm <- rbind(resultados_crudos_parfm, data.frame(
              Caso = caso, Escenario = nombre_escenario, Paquete = "parfm", Modelo = modelo, Censura = tc, Replica = i,
              B1_Est = est_b1, B1_SE = se_b1, B1_Cov = b1_cov,
              B2_Est = est_b2, B2_SE = se_b2, B2_Cov = b2_cov,
              Th_Est = est_th, Th_SE = se_th, Th_Cov = th_cov_log,
              Tiempo_Segundos = t_ejecucion, Memoria_MB = ram_uso, Convergencia = 1
            ))
          } else {
            resultados_crudos_parfm <- rbind(resultados_crudos_parfm, data.frame(
              Caso = caso, Escenario = nombre_escenario, Paquete = "parfm", Modelo = modelo, Censura = tc, Replica = i,
              B1_Est = NA, B1_SE = NA, B1_Cov = NA,
              B2_Est = NA, B2_SE = NA, B2_Cov = NA,
              Th_Est = NA, Th_SE = NA, Th_Cov = NA,
              Tiempo_Segundos = t_ejecucion, Memoria_MB = ram_uso, Convergencia = 0
            ))
          }
        }
        
        datos_validos <- subset(resultados_crudos_parfm, 
                                Caso == caso & Escenario == nombre_escenario & 
                                  Modelo == modelo & Censura == tc & Convergencia == 1)
        Nc <- nrow(datos_validos)
        TC <- (Nc / N_simulaciones) * 100
        
        if (Nc > 0) {
          # Métricas Beta 1
          b1_bias   <- mean(datos_validos$B1_Est) - beta1_real
          b1_se_emp <- ifelse(Nc > 1, sd(datos_validos$B1_Est), 0)
          b1_ecm    <- mean((datos_validos$B1_Est - beta1_real)^2)
          b1_pc     <- mean(datos_validos$B1_Cov) * 100
          
          # Métricas Beta 2
          b2_bias   <- mean(datos_validos$B2_Est) - beta2_real
          b2_se_emp <- ifelse(Nc > 1, sd(datos_validos$B2_Est), 0)
          b2_ecm    <- mean((datos_validos$B2_Est - beta2_real)^2)
          b2_pc     <- mean(datos_validos$B2_Cov) * 100
          
          # Métricas Theta
          th_bias   <- mean(datos_validos$Th_Est) - theta_real
          th_se_emp <- ifelse(Nc > 1, sd(datos_validos$Th_Est), 0)
          th_ecm    <- mean((datos_validos$Th_Est - theta_real)^2)
          th_pc     <- mean(datos_validos$Th_Cov) * 100
          
          t_mediana <- round(median(datos_validos$Tiempo_Segundos), 4)
          ram_mediana <- round(median(datos_validos$Memoria_MB), 4)
          
          cat(sprintf("  Cen: %.2f | Conv: %3.1f%% | T_Mediano: %.3fs | RAM: %.2fMB\n", tc, TC, t_mediana, ram_mediana))
          
          nueva_fila_agregada <- data.frame(
            Caso = caso, Escenario = nombre_escenario, Paquete = "parfm", Modelo = modelo, Censura = tc,
            Beta1_True = beta1_real, Beta2_True = beta2_real, Theta_True = theta_real, Lambda_True = lambda_real, Rho_True = rho_real,
            Convergencia_Pct = TC, Tiempo_Segundos = t_mediana, Memoria_MB = ram_mediana,
            Beta1_Bias = b1_bias, Beta1_SE = b1_se_emp, Beta1_ECM = b1_ecm, Beta1_PC = b1_pc,
            Beta2_Bias = b2_bias, Beta2_SE = b2_se_emp, Beta2_ECM = b2_ecm, Beta2_PC = b2_pc,
            Theta_Bias = th_bias, Theta_SE = th_se_emp, Theta_ECM = th_ecm, Theta_PC = th_pc
          )
        } else {
          cat(sprintf("  Cen: %.2f | Conv: 0.0%% | El modelo no convergió.\n", tc))
          nueva_fila_agregada <- data.frame(
            Caso = caso, Escenario = nombre_escenario, Paquete = "parfm", Modelo = modelo, Censura = tc,
            Beta1_True = beta1_real, Beta2_True = beta2_real, Theta_True = theta_real, Lambda_True = lambda_real, Rho_True = rho_real,
            Convergencia_Pct = 0, Tiempo_Segundos = NA, Memoria_MB = NA,
            Beta1_Bias = NA, Beta1_SE = NA, Beta1_ECM = NA, Beta1_PC = NA,
            Beta2_Bias = NA, Beta2_SE = NA, Beta2_ECM = NA, Beta2_PC = NA,
            Theta_Bias = NA, Theta_SE = NA, Theta_ECM = NA, Theta_PC = NA
          )
        }
        resultados_agregados_parfm <- rbind(resultados_agregados_parfm, nueva_fila_agregada)
        
        write_xlsx(list("Agregados_Parfm" = resultados_agregados_parfm, 
                        "Crudos_Parfm" = resultados_crudos_parfm), 
                   "Resultados_Parfm_8Casos_oficial.xlsx")
      }
      gc()
    }
  }
}


