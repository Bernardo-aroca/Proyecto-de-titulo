##############################################
# Gráficos Comparativos de Simulación
#################################################
setwd("C:/Users/Bernardo Aroca/OneDrive/Escritorio/tesis")

library(readxl)
library(dplyr)
library(ggplot2)
library(ggrepel)

# 1. Crear carpeta dedicada dentro de tesis
nombre_carpeta <- "Graficos_Comparacion_Final"
ruta_carpeta   <- file.path(ruta_base, nombre_carpeta)

if (!dir.exists(ruta_carpeta)) {
  dir.create(ruta_carpeta, recursive = TRUE)
}

usar_pc_log_extrafrail <- TRUE

#############################################
# Función de formato numérico para etiquetas
#############################################
format_num_grafico <- function(x) {
  sapply(x, function(val) {
    if (is.na(val)) return(NA_character_)
    if (abs(val) < 0.0001 && val != 0) {
      return(formatC(val, format = "e", digits = 1))
    } else if (abs(val) >= 10) {
      return(sprintf("%.2f", val))
    } else {
      return(sprintf("%.4f", val))
    }
  })
}

#############################################
# 2. Carga y estandarización de bases
#############################################
df_extrafrail <- read_excel("Resultados_Extrafrail_8Casos_oficial.xlsx", sheet = "Crudos_extra")
df_parfm      <- read_excel("Resultados_Parfm_Oficial.xlsx", sheet = "Agregados_Parfm")

df_extrafrail_limpio <- df_extrafrail %>%
  mutate(
    Caso     = as.numeric(Caso),
    Censura  = as.numeric(Censura),
    Modelo   = ifelse(tolower(Modelo) == "gamma", "Gamma", "IG"),
    Theta_PC_Plot = if (usar_pc_log_extrafrail && "Theta_PC_Log" %in% names(.)) Theta_PC_Log else Theta_PC
  )

df_parfm_limpio <- df_parfm %>%
  mutate(
    Caso     = as.numeric(Caso),
    Censura  = as.numeric(Censura),
    Modelo   = ifelse(tolower(Modelo) == "gamma", "Gamma", "IG"),
    Theta_PC_Plot = Theta_PC
  )

vars_select <- c(
  "Caso", "Escenario", "Censura", "Paquete", "Modelo",
  "Tiempo_Segundos", "Memoria_MB",
  "Beta1_Bias", "Beta1_SE", "Beta1_ECM", "Beta1_PC",
  "Beta2_Bias", "Beta2_SE", "Beta2_ECM", "Beta2_PC",
  "Theta_Bias", "Theta_SE", "Theta_ECM", "Theta_PC_Plot"
)

df_total <- bind_rows(
  df_extrafrail_limpio %>% dplyr::select(all_of(vars_select)),
  df_parfm_limpio      %>% dplyr::select(all_of(vars_select))
)

#############################################
# 3. Función generadora de paneles
#############################################
generar_grafico_panel <- function(datos, y_var, titulo, subtitulo, colores, y_lab = "Valor", ref_line = NULL) {
  pd <- position_dodge(width = 0.3)
  
  p <- ggplot(datos, aes(x = factor(Censura), y = .data[[y_var]], color = Paquete, group = Paquete))
  
  if (!is.null(ref_line)) {
    p <- p + geom_hline(yintercept = ref_line, linetype = "dashed", color = "grey45", linewidth = 0.6)
  }
  
  p <- p +
    geom_line(linewidth = 0.85, position = pd, na.rm = TRUE) +
    geom_point(size = 2.2, position = pd, na.rm = TRUE) +
    geom_text_repel(
      aes(label = format_num_grafico(.data[[y_var]])),
      position = pd,
      size = 2.7,
      box.padding = 0.35,
      point.padding = 0.25,
      segment.color = "grey55",
      na.rm = TRUE,
      show.legend = FALSE,
      max.overlaps = 40
    ) +
    facet_wrap(~ Caso, ncol = 4, scales = "free_y", labeller = labeller(Caso = function(x) paste("Caso", x))) +
    scale_color_manual(values = colores) +
    labs(title = titulo, subtitle = subtitulo, x = "Nivel de Censura", y = y_lab) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 13)
    )
  
  return(p)
}

#############################################
# 4. Bucle de exportación (72 PDFs en Graficos_Comparacion_Final/)
#############################################
escenarios <- unique(df_total$Escenario)
modelos    <- c("Gamma", "IG")

col_cp <- c("extrafrail" = "#8338EC", "parfm" = "#FF006E")
col_b1 <- c("extrafrail" = "#E63946", "parfm" = "#1D3557")
col_b2 <- c("extrafrail" = "#F4A261", "parfm" = "#2A9D8F")
col_th <- c("extrafrail" = "#9C6644", "parfm" = "#5C677D")

guardar_pdf <- function(plot_obj, filename) {
  ggsave(file.path(ruta_carpeta, filename), plot = plot_obj, width = 11, height = 7, dpi = 300)
}

cat("Generando gráficos en:", ruta_carpeta, "...\n")

for (esc in escenarios) {
  for (mod in modelos) {
    
    df_plot <- df_total %>% filter(Escenario == esc, Modelo == mod)
    if (nrow(df_plot) == 0) next
    
    nombre_limpio_esc <- gsub("[ ()]", "", esc)
    prefijo_archivo   <- paste0(nombre_limpio_esc, "_", mod)
    subtitulo_graf    <- paste0("Modelo ", mod, " | ", esc)
    
    # Rendimiento Computacional (Tiempo y RAM)
    guardar_pdf(generar_grafico_panel(df_plot, "Tiempo_Segundos", "Tiempo de Ejecución (s)", subtitulo_graf, col_cp, y_lab = "Segundos (s)"),
                paste0("Tiempo_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Memoria_MB", "Uso Máximo de Memoria RAM (MB)", subtitulo_graf, col_cp, y_lab = "Memoria (MB)"),
                paste0("RAM_", prefijo_archivo, ".pdf"))
    
    # Parámetro Beta 1
    guardar_pdf(generar_grafico_panel(df_plot, "Beta1_Bias", "Sesgo (Bias) - Beta 1", subtitulo_graf, col_b1),
                paste0("Beta1_Bias_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Beta1_SE", "Error Estándar (SE) - Beta 1", subtitulo_graf, col_b1),
                paste0("Beta1_SE_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Beta1_ECM", "Error Cuadrático Medio (ECM) - Beta 1", subtitulo_graf, col_b1),
                paste0("Beta1_ECM_", prefijo_archivo, ".pdf"))
    
    # Parámetro Beta 2 
    guardar_pdf(generar_grafico_panel(df_plot, "Beta2_Bias", "Sesgo (Bias) - Beta 2", subtitulo_graf, col_b2),
                paste0("Beta2_Bias_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Beta2_SE", "Error Estándar (SE) - Beta 2", subtitulo_graf, col_b2),
                paste0("Beta2_SE_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Beta2_ECM", "Error Cuadrático Medio (ECM) - Beta 2", subtitulo_graf, col_b2),
                paste0("Beta2_ECM_", prefijo_archivo, ".pdf"))
    
    # Parámetro de Fragilidad Theta 
    guardar_pdf(generar_grafico_panel(df_plot, "Theta_Bias", "Sesgo (Bias) - Varianza Clúster (Theta)", subtitulo_graf, col_th),
                paste0("Theta_Bias_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Theta_SE", "Error Estándar (SE) - Varianza Clúster (Theta)", subtitulo_graf, col_th),
                paste0("Theta_SE_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Theta_ECM", "Error Cuadrático Medio (ECM) - Varianza Clúster (Theta)", subtitulo_graf, col_th),
                paste0("Theta_ECM_", prefijo_archivo, ".pdf"))
    guardar_pdf(generar_grafico_panel(df_plot, "Theta_PC_Plot", "Probabilidad de Cobertura 95% (PC) - Varianza Clúster (Theta)", subtitulo_graf, col_th, y_lab = "Cobertura (%)", ref_line = 95),
                paste0("Theta_PC_", prefijo_archivo, ".pdf"))
  }
}

