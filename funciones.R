# funciones.R -------------------------------------------------------------
# Funciones de análisis (SeqArray) y generación de los reportes PDF y web
# para la aplicación "Resistencia a insecticidas".

# -------------------------------------------------------------------------
# 1. Análisis de genotipos con SeqArray
# -------------------------------------------------------------------------

# Traduce el genotipo codificado (p. ej. "0/2") a nucleótidos ("A/T")
obtener_nt <- function(allele, genotipo) {
  if (is.na(allele) || is.na(genotipo)) return(NA_character_)
  alelos <- strsplit(allele, ",", fixed = TRUE)[[1]]
  gt <- suppressWarnings(as.numeric(strsplit(genotipo, "/", fixed = TRUE)[[1]]))
  if (length(gt) == 0 || anyNA(gt) || any(gt < 0 | gt >= length(alelos))) {
    return(NA_character_)
  }
  paste(alelos[gt + 1], collapse = "/")
}

# Interpreta el genotipo de un SNP frente a los alelos ref/alt de la base
interpretar <- function(ref, alt, allele, genotipo) {
  if (is.na(allele)) return("No detectado en el archivo")
  if (is.na(genotipo)) return("Sin genotipo")
  alelos <- strsplit(allele, ",", fixed = TRUE)[[1]]
  gt <- suppressWarnings(as.numeric(strsplit(genotipo, "/", fixed = TRUE)[[1]]))
  if (length(gt) == 0 || anyNA(gt) || any(gt < 0 | gt >= length(alelos))) {
    return("Sin genotipo")
  }
  obs <- alelos[gt + 1]
  if (all(obs == ref)) return("Ausente")
  if (all(obs == alt)) return("Homocigoto resistente")
  if (any(obs == alt)) return("Heterocigoto")
  "Otro alelo"
}

# Presencia/ausencia del alelo de resistencia según el estado del genotipo
clasificar_resistencia <- function(estado) {
  ifelse(
    estado %in% c("Homocigoto resistente", "Heterocigoto"), "Presente",
    ifelse(estado == "Ausente", "Ausente", "No evaluable")
  )
}

# Normaliza la base de datos y valida las columnas requeridas
.normalizar_base <- function(resistencia) {
  names(resistencia) <- tolower(trimws(names(resistencia)))
  requeridas <- c(
    "gen", "mutacion", "cromosoma", "posicion", "ref", "alt",
    "tipo_insecticida"
  )
  faltan <- setdiff(requeridas, names(resistencia))
  if (length(faltan) > 0) {
    stop(
      "DataBase.csv no contiene las columnas requeridas: ",
      paste(faltan, collapse = ", "), "."
    )
  }

  limpiar <- function(x) {
    x <- trimws(as.character(x))
    x[!is.na(x) & x == ""] <- NA_character_
    x
  }

  pos <- suppressWarnings(as.numeric(limpiar(resistencia$posicion)))
  if (anyNA(pos)) {
    stop("Hay posiciones vacías o no numéricas en la columna 'posicion' de DataBase.csv.")
  }

  db <- data.frame(
    gen = limpiar(resistencia$gen),
    mutacion = limpiar(resistencia$mutacion),
    cromosoma = limpiar(resistencia$cromosoma),
    posicion = as.integer(pos),
    ref = toupper(limpiar(resistencia$ref)),
    alt = toupper(limpiar(resistencia$alt)),
    Tipo_Insecticida = limpiar(resistencia$tipo_insecticida),
    stringsAsFactors = FALSE
  )

  for (col in c("gen", "mutacion", "cromosoma", "ref", "alt", "Tipo_Insecticida")) {
    if (anyNA(db[[col]])) {
      stop("Hay valores vacíos en la columna '", col, "' de DataBase.csv.")
    }
  }
  db
}

# Lee DataBase.csv (detecta separador "," o ";" y BOM de Excel)
leer_base <- function(ruta = "DataBase.csv") {
  if (!file.exists(ruta)) {
    stop("No se encontró el archivo DataBase.csv en la carpeta de la aplicación.")
  }
  primera <- readLines(ruta, n = 1, warn = FALSE, encoding = "UTF-8")
  primera <- sub("^\ufeff", "", primera)
  sep <- if (grepl(";", primera, fixed = TRUE) && !grepl(",", primera, fixed = TRUE)) ";" else ","
  db <- utils::read.csv(
    ruta, sep = sep, fileEncoding = "UTF-8-BOM",
    stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE
  )
  .normalizar_base(db)
}

# Abre el GDS, filtra las posiciones de interés con seqSetFilterPos y extrae
# los genotipos con seqGetData / seqApply.
analizar_gds <- function(ruta_gds, resistencia, nombre_archivo = basename(ruta_gds)) {
  resistencia <- .normalizar_base(resistencia)

  gds <- SeqArray::seqOpen(ruta_gds, readonly = TRUE)
  on.exit(SeqArray::seqClose(gds), add = TRUE)

  info <- SeqArray::seqSummary(gds, check = "none", verbose = FALSE)
  muestras <- as.character(SeqArray::seqGetData(gds, "sample.id"))

  # Filtrar en el propio GDS solo las posiciones presentes en la base de datos
  SeqArray::seqSetFilterPos(
    gds,
    chr = resistencia$cromosoma,
    pos = resistencia$posicion,
    verbose = FALSE
  )

  n_variantes <- length(SeqArray::seqGetData(gds, "variant.id"))

  if (n_variantes == 0) {
    variantes <- data.frame(
      chr = character(0), pos = integer(0), allele = character(0),
      stringsAsFactors = FALSE
    )
    genotipos <- matrix(character(0), nrow = 0, ncol = length(muestras))
  } else {
    variantes <- data.frame(
      chr = as.character(SeqArray::seqGetData(gds, "chromosome")),
      pos = as.integer(SeqArray::seqGetData(gds, "position")),
      allele = as.character(SeqArray::seqGetData(gds, "allele")),
      stringsAsFactors = FALSE
    )

    # Genotipo por variante y por muestra (matriz: variantes x muestras)
    lista_gt <- SeqArray::seqApply(
      gds, "genotype",
      function(x) {
        apply(x, 2, function(a) {
          if (anyNA(a)) NA_character_ else paste(a, collapse = "/")
        })
      },
      as.is = "list"
    )
    genotipos <- do.call(rbind, lista_gt)
    if (is.null(dim(genotipos)) || ncol(genotipos) != length(muestras)) {
      genotipos <- matrix(genotipos, ncol = length(muestras), byrow = TRUE)
    }
  }

  # Una fila por variante y muestra encontrada en el archivo
  res <- do.call(rbind, lapply(seq_along(muestras), function(s) {
    data.frame(
      chr = variantes$chr,
      pos = variantes$pos,
      allele = variantes$allele,
      muestra = muestras[s],
      genotipo = genotipos[, s],
      stringsAsFactors = FALSE
    )
  }))
  if (is.null(res)) {
    res <- data.frame(
      chr = character(0), pos = integer(0), allele = character(0),
      muestra = character(0), genotipo = character(0),
      stringsAsFactors = FALSE
    )
  }

  resultado <- dplyr::left_join(
    resistencia, res,
    by = c("cromosoma" = "chr", "posicion" = "pos")
  )

  n <- nrow(resultado)
  resultado$nucleotidos <- vapply(
    seq_len(n),
    function(i) obtener_nt(resultado$allele[i], resultado$genotipo[i]),
    character(1)
  )
  resultado$estado <- vapply(
    seq_len(n),
    function(i) interpretar(resultado$ref[i], resultado$alt[i],
                            resultado$allele[i], resultado$genotipo[i]),
    character(1)
  )
  resultado$detectado <- ifelse(is.na(resultado$allele), "No", "Sí")
  resultado$alelo_resistencia <- clasificar_resistencia(resultado$estado)

  resultado <- resultado[, c(
    "gen", "mutacion", "cromosoma", "posicion", "ref", "alt",
    "Tipo_Insecticida", "muestra", "detectado", "allele",
    "genotipo", "nucleotidos", "estado", "alelo_resistencia"
  )]

  list(
    tabla = resultado,
    archivo = nombre_archivo,
    muestras = muestras,
    genes = unique(as.character(resistencia$gen)),
    total_variantes = info$num.variant,
    total_muestras = info$num.sample
  )
}

# Resúmenes numéricos compartidos por el reporte PDF y el reporte web
calcular_resumen <- function(res) {
  clave <- paste(res$cromosoma, res$posicion)
  detectado <- res$detectado == "Sí"
  resistencia_presente <- res$alelo_resistencia == "Presente"
  genes_eval <- unique(as.character(res$gen))

  resumen_genes <- do.call(rbind, lapply(genes_eval, function(g) {
    d <- res[res$gen == g, , drop = FALSE]
    cl <- paste(d$cromosoma, d$posicion)
    data.frame(
      gen = g,
      evaluados = length(unique(cl)),
      detectados = length(unique(cl[d$detectado == "Sí"])),
      resistencia = length(unique(cl[d$alelo_resistencia == "Presente"])),
      stringsAsFactors = FALSE
    )
  }))

  list(
    clave = clave,
    n_registros = nrow(res),
    n_snp = length(unique(clave)),
    detectado = detectado,
    resistencia_presente = resistencia_presente,
    n_detectados = length(unique(clave[detectado])),
    n_resistencia = length(unique(clave[resistencia_presente])),
    genes_eval = genes_eval,
    resumen_genes = resumen_genes,
    genes_con_resistencia = resumen_genes$gen[resumen_genes$resistencia > 0]
  )
}

# -------------------------------------------------------------------------
# 2. Reporte PDF (dispositivo gráfico base de R, sin dependencias externas)
# -------------------------------------------------------------------------

.W <- 8.27
.H <- 11.69
.M <- 0.55
.X0 <- .M
.X1 <- .W - .M
.ANCHO <- .X1 - .X0

.AZUL <- "#1F3864"
.AZUL_CLARO <- "#D9E2F3"
.GRIS <- "#F2F2F2"
.GRIS_LINEA <- "#BFBFBF"
.TEXTO <- "#1A1A1A"
.ROJO <- "#B00020"
.VERDE <- "#1E6B34"
.GRIS_TXT <- "#595959"

# Parte un texto en líneas que caben en 'ancho' pulgadas
.wrap_lineas <- function(texto, ancho, cex, font = 1) {
  texto <- as.character(texto)
  if (length(texto) == 0 || is.na(texto) || !nzchar(texto)) return("")
  palabras <- strsplit(texto, "\\s+")[[1]]
  lineas <- character(0)
  actual <- ""
  for (p in palabras) {
    prueba <- if (nzchar(actual)) paste(actual, p) else p
    if (graphics::strwidth(prueba, units = "inches", cex = cex, font = font) <= ancho) {
      actual <- prueba
    } else {
      if (nzchar(actual)) lineas <- c(lineas, actual)
      # Trocear palabras que no caben ni solas
      while (graphics::strwidth(p, units = "inches", cex = cex, font = font) > ancho && nchar(p) > 1) {
        k <- nchar(p)
        while (k > 1 && graphics::strwidth(substr(p, 1, k), units = "inches", cex = cex, font = font) > ancho) {
          k <- k - 1
        }
        lineas <- c(lineas, substr(p, 1, k))
        p <- substr(p, k + 1, nchar(p))
      }
      actual <- p
    }
  }
  if (nzchar(actual)) lineas <- c(lineas, actual)
  if (length(lineas) == 0) lineas <- ""
  lineas
}

.nueva_pagina <- function() {
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, .W), ylim = c(0, .H), xaxs = "i", yaxs = "i")
}

.pie_pagina <- function(pagina, total, archivo) {
  graphics::segments(.X0, 0.62, .X1, 0.62, col = .GRIS_LINEA, lwd = 0.6)
  graphics::text(.X0, 0.40,
    paste0("Reporte de resistencia a insecticidas  |  ", archivo),
    adj = c(0, 0.5), cex = 0.6, col = .GRIS_TXT
  )
  graphics::text(.X1, 0.40, paste0("Página ", pagina, " de ", total),
    adj = c(1, 0.5), cex = 0.6, col = .GRIS_TXT
  )
}

.titulo_seccion <- function(texto, y, cex = 0.95) {
  graphics::text(.X0, y, texto, adj = c(0, 0.5), cex = cex, font = 2, col = .AZUL)
  graphics::segments(.X0, y - 0.14, .X1, y - 0.14, col = .AZUL_CLARO, lwd = 1.5)
  y - 0.14
}

.fmt_num <- function(x) {
  formatC(x, format = "d", big.mark = ".", decimal.mark = ",")
}

.fmt_pos <- function(x) {
  format(x, big.mark = ".", decimal.mark = ",", scientific = FALSE, trim = TRUE)
}

# Mide (sin dibujar) una tabla: cabecera y filas ya envueltas en líneas
.medir_tabla <- function(celdas, titulos, anchos, cex, line_h, pad) {
  cab <- lapply(seq_along(titulos), function(j) {
    .wrap_lineas(titulos[j], anchos[j] - 0.10, cex = cex, font = 2)
  })
  cab_h <- max(lengths(cab)) * line_h + 2 * pad

  filas <- lapply(seq_len(nrow(celdas)), function(i) {
    lapply(seq_along(anchos), function(j) {
      .wrap_lineas(celdas[i, j], anchos[j] - 0.10, cex = cex, font = 1)
    })
  })
  altos <- vapply(filas, function(f) {
    if (length(f) == 0) return(0)
    max(lengths(f)) * line_h + 2 * pad
  }, numeric(1))

  list(cab = cab, cab_h = cab_h, filas = filas, altos = altos,
       total_h = cab_h + sum(altos))
}

# Dibuja cabecera + las filas indicadas de una tabla medida
.dibujar_tabla <- function(tab, indices, anchos, x0, y_tope, cex, line_h, pad,
                           colores = NULL, resaltar_cabecera = TRUE) {
  xbordes <- c(x0, x0 + cumsum(anchos))
  xder <- xbordes[length(xbordes)]
  y <- y_tope

  graphics::rect(x0, y - tab$cab_h, xder, y, col = .AZUL, border = NA)
  for (j in seq_along(anchos)) {
    lineas <- tab$cab[[j]]
    for (k in seq_along(lineas)) {
      graphics::text(
        xbordes[j] + 0.05,
        y - pad - (k - 0.5) * line_h,
        lineas[k],
        adj = c(0, 0.5), cex = cex, font = 2, col = "white"
      )
    }
  }
  y <- y - tab$cab_h

  for (pos in seq_along(indices)) {
    idx <- indices[pos]
    h <- tab$altos[idx]
    relleno <- if (pos %% 2 == 0) .GRIS else "white"
    graphics::rect(x0, y - h, xder, y, col = relleno, border = NA)
    graphics::segments(xbordes, y, xbordes, y, col = .GRIS_LINEA, lwd = 0.5)
    graphics::segments(xbordes, y - h, xbordes, y - h, col = .GRIS_LINEA, lwd = 0.5)
    for (j in seq_along(anchos)) {
      lineas <- tab$filas[[idx]][[j]]
      col_txt <- .TEXTO
      if (!is.null(colores)) col_txt <- colores[idx, j]
      for (k in seq_along(lineas)) {
        graphics::text(
          xbordes[j] + 0.05,
          y - pad - (k - 0.5) * line_h,
          lineas[k],
          adj = c(0, 0.5), cex = cex, col = col_txt
        )
      }
    }
    y <- y - h
  }

  graphics::segments(xbordes, y, xbordes, y_tope, col = .GRIS_LINEA, lwd = 0.5)
  graphics::segments(x0, y, xder, y, col = .GRIS_LINEA, lwd = 0.5)
  graphics::segments(x0, y_tope, xder, y_tope, col = .GRIS_LINEA, lwd = 0.5)
  y
}

# Divide las filas de una tabla medida en páginas según el alto disponible.
# La primera página puede tener un alto disponible distinto al de las siguientes.
.paginar_tabla <- function(tab, disponible_primera, disponible_continuacion) {
  paginas <- list()
  actual <- integer(0)
  usado <- tab$cab_h
  disponible <- disponible_primera
  for (i in seq_along(tab$altos)) {
    if (length(actual) > 0 && usado + tab$altos[i] > disponible) {
      paginas[[length(paginas) + 1]] <- actual
      actual <- integer(0)
      usado <- tab$cab_h
      disponible <- disponible_continuacion
    }
    actual <- c(actual, i)
    usado <- usado + tab$altos[i]
  }
  if (length(actual) > 0 || length(paginas) == 0) {
    paginas[[length(paginas) + 1]] <- actual
  }
  paginas
}

# Dibuja tarjetas de resumen (valor grande + etiqueta)
.dibujar_tarjetas <- function(y_tope, valores, etiquetas, colores) {
  n <- length(valores)
  gap <- 0.12
  w <- (.ANCHO - gap * (n - 1)) / n
  h <- 0.82
  for (i in seq_len(n)) {
    xl <- .X0 + (i - 1) * (w + gap)
    graphics::rect(xl, y_tope - h, xl + w, y_tope, col = "#F2F5FA", border = "#D0D7E5")
    graphics::rect(xl, y_tope - h, xl + 0.06, y_tope, col = colores[i], border = NA)
    graphics::text(xl + 0.16, y_tope - 0.29, valores[i],
      adj = c(0, 0.5), cex = 1.35, font = 2, col = colores[i]
    )
    graphics::text(xl + 0.16, y_tope - 0.60, etiquetas[i],
      adj = c(0, 0.5), cex = 0.60, col = "#404040"
    )
  }
  y_tope - h
}

# Dibuja una lista de viñetas con sangría francesa y devuelve la nueva y
.dibujar_vinetas <- function(textos, y, x, ancho, cex = 0.78, col = .TEXTO,
                             line_h = 0.17, sep = 0.05) {
  for (t in textos) {
    lineas <- .wrap_lineas(t, ancho - 0.16, cex = cex)
    graphics::text(x, y, "-", adj = c(0, 0.5), cex = cex, col = col)
    for (k in seq_along(lineas)) {
      graphics::text(x + 0.14, y, lineas[k], adj = c(0, 0.5), cex = cex, col = col)
      y <- y - line_h
    }
    y <- y - sep
  }
  y + sep
}

# Calcula cuántos elementos de una lista de viñetas caben sin bajar de y_min
.recortar_vinetas <- function(textos, y_inicio, y_min, ancho, cex = 0.78,
                              line_h = 0.17, sep = 0.05) {
  y <- y_inicio
  n <- 0L
  for (t in textos) {
    nl <- length(.wrap_lineas(t, ancho - 0.16, cex = cex))
    if (y - nl * line_h - sep < y_min) break
    y <- y - nl * line_h - sep
    n <- n + 1L
  }
  list(textos = textos[seq_len(n)], truncado = n < length(textos))
}

# Genera el reporte PDF a partir de la lista devuelta por analizar_gds()
generar_reporte_pdf <- function(ruta_pdf, analisis) {
  res <- analisis$tabla
  archivo <- analisis$archivo
  muestras <- analisis$muestras
  genes <- analisis$genes

  # --- Dispositivo PDF (se abre antes de medir textos con strwidth) -------
  grDevices::pdf(
    file = ruta_pdf, width = .W, height = .H,
    encoding = "ISOLatin1", useDingbats = FALSE
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(0, 0, 0, 0), family = "sans")

  # --- Resúmenes numéricos ------------------------------------------------
  rs <- calcular_resumen(res)
  n_registros <- rs$n_registros
  n_snp <- rs$n_snp
  detectado <- rs$detectado
  resistencia_presente <- rs$resistencia_presente
  n_detectados <- rs$n_detectados
  n_resistencia <- rs$n_resistencia
  genes_eval <- rs$genes_eval
  resumen_genes <- rs$resumen_genes
  genes_con_resistencia <- rs$genes_con_resistencia

  # --- Tabla "Resumen por gen" -------------------------------------------
  celdas_genes <- cbind(
    resumen_genes$gen,
    as.character(resumen_genes$evaluados),
    as.character(resumen_genes$detectados),
    as.character(resumen_genes$resistencia)
  )
  titulos_genes <- c("Gen", "SNP evaluados", "SNP detectados", "Alelos de resistencia")
  anchos_genes <- c(1.55, 1.55, 1.55, .ANCHO - 3 * 1.55)
  cex_tabla <- 0.66
  line_h <- 0.155
  pad <- 0.045
  tab_genes <- .medir_tabla(celdas_genes, titulos_genes, anchos_genes, cex_tabla, line_h, pad)

  # --- Tabla "Detalle de SNP evaluados" ----------------------------------
  celdas_det <- cbind(
    res$gen,
    res$mutacion,
    res$cromosoma,
    .fmt_pos(res$posicion),
    res$Tipo_Insecticida,
    res$muestra,
    res$detectado,
    ifelse(is.na(res$nucleotidos), "-", res$nucleotidos),
    res$estado,
    res$alelo_resistencia
  )
  titulos_det <- c(
    "Gen", "Mutación", "Crom.", "Posición", "Insecticida", "Muestra",
    "SNP en archivo", "Alelo(s)", "Estado", "Alelo de resistencia"
  )
  anchos_det <- c(0.46, 0.84, 0.48, 0.68, 1.04, 0.72, 0.56, 0.58, 0.90, 0.91)
  anchos_det[10] <- .ANCHO - sum(anchos_det[1:9])
  tab_det <- .medir_tabla(celdas_det, titulos_det, anchos_det, cex_tabla, line_h, pad)

  # Colores por celda en la tabla de detalle
  colores_det <- matrix(.TEXTO, nrow = nrow(celdas_det), ncol = ncol(celdas_det))
  colores_det[, 9] <- ifelse(res$estado == "Homocigoto resistente" | res$estado == "Heterocigoto", .ROJO,
    ifelse(res$estado == "Ausente", .VERDE, .GRIS_TXT))
  colores_det[, 10] <- ifelse(res$alelo_resistencia == "Presente", .ROJO,
    ifelse(res$alelo_resistencia == "Ausente", .VERDE, .GRIS_TXT))

  # --- Distribución vertical de la página 2 ------------------------------
  y_titulo_genes <- 11.02
  y_inicio_tab_genes <- y_titulo_genes - 0.36
  y_fin_tab_genes <- y_inicio_tab_genes - tab_genes$total_h

  y_titulo_det <- y_fin_tab_genes - 0.42
  y_inicio_tab_det <- y_titulo_det - 0.34
  y_tope_cont <- 10.62
  y_min <- 0.80

  disponible_primera <- y_inicio_tab_det - y_min
  disponible_cont <- y_tope_cont - y_min
  paginas_det <- .paginar_tabla(tab_det, disponible_primera, disponible_cont)
  total_paginas <- 1 + length(paginas_det)

  # ======================= PÁGINA 1 ======================================
  .nueva_pagina()

  # Banda de título
  graphics::rect(.X0, 10.34, .X1, 11.14, col = .AZUL, border = NA)
  graphics::text(.X0 + 0.22, 10.92, "Reporte de resistencia a insecticidas",
    adj = c(0, 0.5), cex = 1.55, font = 2, col = "white"
  )
  graphics::text(.X0 + 0.22, 10.57,
    "Análisis de SNP asociados a resistencia en el archivo genotipado",
    adj = c(0, 0.5), cex = 0.82, col = .AZUL_CLARO
  )

  # --- Información del análisis ------------------------------------------
  y <- .titulo_seccion("Información del análisis", 9.90) - 0.22
  cex_info <- 0.80
  campos <- list(
    c("Archivo analizado", archivo),
    c("Muestra(s)", paste(muestras, collapse = ", ")),
    c("Genes evaluados", paste(genes, collapse = ", ")),
    c("Variantes totales en el archivo", .fmt_num(analisis$total_variantes)),
    c("Fecha de generación", format(Sys.time(), "%Y-%m-%d %H:%M"))
  )
  x_valor <- .X0 + 2.80
  ancho_valor <- .X1 - x_valor - 0.05
  for (campo in campos) {
    lineas <- .wrap_lineas(campo[2], ancho_valor, cex = cex_info)
    graphics::text(.X0 + 0.05, y, paste0(campo[1], ":"),
      adj = c(0, 0.5), cex = cex_info, font = 2, col = "#333333"
    )
    for (k in seq_along(lineas)) {
      graphics::text(x_valor, y, lineas[k], adj = c(0, 0.5), cex = cex_info, col = .TEXTO)
      y <- y - 0.19
    }
    y <- y - 0.09
  }

  # --- Resultado global ---------------------------------------------------
  y <- .titulo_seccion("Resultado global", y - 0.06) - 0.40
  y <- .dibujar_tarjetas(
    y,
    valores = c(
      as.character(n_snp),
      paste0(n_detectados, "/", n_snp),
      paste0(n_resistencia, "/", n_snp),
      as.character(length(genes_eval))
    ),
    etiquetas = c("SNP evaluados", "SNP detectados", "Alelos de resistencia", "Genes evaluados"),
    colores = c(.AZUL, .AZUL, if (n_resistencia > 0) .ROJO else .VERDE, .AZUL)
  )

  y <- y - 0.32
  if (n_resistencia > 0) {
    graphics::text(.X0 + 0.05, y,
      "Se detectaron alelos asociados a resistencia a insecticidas en el archivo analizado.",
      adj = c(0, 0.5), cex = 0.84, font = 2, col = .ROJO
    )
  } else {
    graphics::text(.X0 + 0.05, y,
      "No se detectaron alelos asociados a resistencia a insecticidas en las posiciones evaluadas.",
      adj = c(0, 0.5), cex = 0.84, font = 2, col = .VERDE
    )
  }
  y <- y - 0.24
  lineas_reg <- .wrap_lineas(
    paste0(
      "Registros en la base de datos: ", n_registros,
      "  |  Posiciones únicas evaluadas: ", n_snp,
      "  |  Posiciones detectadas en el archivo: ", n_detectados,
      "  |  Genes con resistencia detectada: ",
      if (length(genes_con_resistencia) > 0) paste(genes_con_resistencia, collapse = ", ") else "ninguno"
    ),
    .ANCHO - 0.10, cex = 0.70
  )
  for (k in seq_along(lineas_reg)) {
    graphics::text(.X0 + 0.05, y, lineas_reg[k],
      adj = c(0, 0.5), cex = 0.70, col = .TEXTO
    )
    if (k < length(lineas_reg)) y <- y - 0.16
  }

  # --- Criterios de interpretación (se miden para reservar su espacio) ----
  criterios <- c(
    "Ausente: el genotipo coincide con el alelo de referencia (no hay alelo de resistencia).",
    "Heterocigoto: el genotipo presenta una copia del alelo de resistencia.",
    "Homocigoto resistente: el genotipo presenta dos copias del alelo de resistencia.",
    "Otro alelo: el genotipo no coincide con los alelos ref/alt de la base de datos.",
    "No detectado en el archivo: la posición evaluada no está presente en el archivo GDS.",
    "Sin genotipo: la posición está en el archivo pero no tiene genotipo asignado."
  )
  cex_crit <- 0.66
  alto_crit <- 0.19
  lineas_crit <- lapply(criterios, function(t) .wrap_lineas(t, .ANCHO - 0.30, cex = cex_crit))
  alto_caja <- sum(lengths(lineas_crit)) * alto_crit + length(lineas_crit) * 0.03 + 0.46

  # Límite inferior de las listas: deja espacio para la caja de criterios
  y_limite_listas <- 0.86 + alto_caja + 0.30

  # --- Alelos de resistencia detectados -----------------------------------
  y <- .titulo_seccion("Alelos de resistencia detectados", y - 0.38) - 0.22
  det <- res[resistencia_presente, , drop = FALSE]
  if (nrow(det) > 0) {
    textos_det <- paste0(
      det$gen, " ", det$mutacion, " (", det$cromosoma, ":", .fmt_pos(det$posicion), ")",
      if (length(muestras) > 1) paste0(" [", det$muestra, "]") else "",
      " - ", det$nucleotidos, " - ", det$estado, " - ", det$Tipo_Insecticida
    )
    rec_det <- .recortar_vinetas(textos_det, y, y_limite_listas, .ANCHO - 0.05, cex = 0.78)
    if (length(rec_det$textos) > 0) {
      y <- .dibujar_vinetas(rec_det$textos, y, .X0 + 0.05, .ANCHO - 0.05, cex = 0.78, col = .TEXTO)
    }
    if (rec_det$truncado) {
      graphics::text(.X0 + 0.19, y - 0.06,
        paste0("Hay más alelos detectados; consulte la tabla de detalle (página 2)."),
        adj = c(0, 0.5), cex = 0.68, font = 3, col = .GRIS_TXT
      )
      y <- y - 0.20
    }
  } else {
    graphics::text(.X0 + 0.05, y, "Ninguno.", adj = c(0, 0.5), cex = 0.78, col = .TEXTO)
    y <- y - 0.17
  }

  # --- Observaciones ------------------------------------------------------
  obs <- res[res$estado %in% c("Otro alelo", "Sin genotipo", "No detectado en el archivo"), , drop = FALSE]
  y <- .titulo_seccion("Observaciones", y - 0.36) - 0.22
  if (nrow(obs) > 0) {
    textos_obs <- paste0(
      obs$gen, " ", obs$mutacion, " (", obs$cromosoma, ":", .fmt_pos(obs$posicion), ")",
      if (length(muestras) > 1) paste0(" [", obs$muestra, "]") else "",
      ": ", obs$estado,
      ifelse(!is.na(obs$nucleotidos), paste0(" (", obs$nucleotidos, ")"), ""),
      " - ", obs$Tipo_Insecticida
    )
    rec_obs <- .recortar_vinetas(textos_obs, y, y_limite_listas, .ANCHO - 0.05, cex = 0.74)
    if (length(rec_obs$textos) > 0) {
      y <- .dibujar_vinetas(rec_obs$textos, y, .X0 + 0.05, .ANCHO - 0.05, cex = 0.74, col = .GRIS_TXT)
    }
    if (rec_obs$truncado) {
      graphics::text(.X0 + 0.19, y - 0.06,
        "Hay más observaciones; consulte la tabla de detalle (página 2).",
        adj = c(0, 0.5), cex = 0.68, font = 3, col = .GRIS_TXT
      )
      y <- y - 0.20
    }
  } else {
    graphics::text(.X0 + 0.05, y, "Sin observaciones adicionales.", adj = c(0, 0.5), cex = 0.76, col = .GRIS_TXT)
    y <- y - 0.17
  }

  # --- Criterios de interpretación ----------------------------------------
  y_caja_top <- max(y - 0.34, 0.86 + alto_caja)
  graphics::rect(.X0, y_caja_top - alto_caja, .X1, y_caja_top, col = "#F7F9FC", border = "#D0D7E5")
  graphics::text(.X0 + 0.12, y_caja_top - 0.20, "Criterios de interpretación",
    adj = c(0, 0.5), cex = 0.74, font = 2, col = .AZUL
  )
  yc <- y_caja_top - 0.42
  for (lineas in lineas_crit) {
    for (k in seq_along(lineas)) {
      graphics::text(.X0 + 0.14, yc, lineas[k], adj = c(0, 0.5), cex = cex_crit, col = .GRIS_TXT)
      yc <- yc - alto_crit
    }
    yc <- yc - 0.03
  }

  .pie_pagina(1, total_paginas, archivo)

  # ======================= PÁGINA 2 ======================================
  .nueva_pagina()

  .titulo_seccion("Resumen por gen", y_titulo_genes, cex = 1.0)
  .dibujar_tabla(tab_genes, seq_len(nrow(celdas_genes)), anchos_genes,
                 .X0, y_inicio_tab_genes, cex_tabla, line_h, pad)

  .titulo_seccion("Detalle de SNP evaluados", y_titulo_det, cex = 1.0)
  .dibujar_tabla(tab_det, paginas_det[[1]], anchos_det, .X0, y_inicio_tab_det,
                 cex_tabla, line_h, pad, colores = colores_det)

  .pie_pagina(2, total_paginas, archivo)

  # ==================== PÁGINAS 3..N (continuación) ======================
  if (length(paginas_det) > 1) {
    for (p in 2:length(paginas_det)) {
      .nueva_pagina()
      y_tit <- 11.02
      .titulo_seccion("Detalle de SNP evaluados (continuación)", y_tit, cex = 1.0)
      .dibujar_tabla(tab_det, paginas_det[[p]], anchos_det, .X0, y_tope_cont,
                     cex_tabla, line_h, pad, colores = colores_det)
      .pie_pagina(1 + p, total_paginas, archivo)
    }
  }

  invisible(ruta_pdf)
}

# -------------------------------------------------------------------------
# 3. Reporte web (HTML) con el mismo contenido y estilo que el PDF
# -------------------------------------------------------------------------

# Hoja de estilos del reporte web y de los controles de la aplicación
css_reporte_html <- function() {
  "
  body { background-color: #EEF1F6; font-family: 'Segoe UI', Arial, sans-serif; }
  .container-fluid { max-width: 1080px; }
  .rep-app-title { color: #1F3864; font-weight: 700; margin: 6px 0 18px 0; }
  .rep-controls { display: flex; flex-wrap: wrap; gap: 12px; align-items: flex-end;
    background: #FFFFFF; border: 1px solid #D0D7E5; border-radius: 10px;
    padding: 16px 18px; margin-bottom: 20px; box-shadow: 0 1px 6px rgba(31,56,100,.06); }
  .rep-controls .form-group { margin-bottom: 0; flex: 1 1 380px; }
  .rep-controls .shiny-input-container { width: 100%; }
  .rep-controls .btn { min-width: 130px; font-weight: 600; }
  .rep-empty { background: #FFFFFF; border: 1px dashed #B9C4D8; border-radius: 10px;
    padding: 44px 20px; text-align: center; color: #595959; font-size: 15px; }
  .rep-wrap { background: #FFFFFF; border: 1px solid #D0D7E5; border-radius: 10px;
    padding: 28px 32px 32px 32px; margin-bottom: 30px;
    box-shadow: 0 2px 10px rgba(31,56,100,.08); color: #1A1A1A; }
  .rep-banner { background: #1F3864; color: #FFFFFF; padding: 22px 26px;
    margin: -28px -32px 24px -32px; border-radius: 10px 10px 0 0; }
  .rep-banner h1 { font-size: 30px; font-weight: 700; margin: 0 0 6px 0; color: #FFFFFF; line-height: 1.2; }
  .rep-banner p { margin: 0; color: #D9E2F3; font-size: 15px; }
  .rep-sec { font-size: 19px; font-weight: 700; color: #1F3864;
    border-bottom: 2px solid #D9E2F3; padding-bottom: 6px; margin: 26px 0 14px 0; }
  .rep-info { display: grid; grid-template-columns: 240px 1fr; gap: 9px 16px; font-size: 15px; }
  .rep-field { display: contents; }
  .rep-label { font-weight: 700; color: #333333; }
  .rep-value { color: #1A1A1A; word-break: break-word; }
  .rep-cards { display: flex; flex-wrap: wrap; gap: 12px; margin: 4px 0 18px 0; }
  .rep-card { flex: 1 1 150px; background: #F2F5FA; border: 1px solid #D0D7E5;
    border-left: 6px solid #1F3864; border-radius: 4px; padding: 12px 14px; min-height: 86px; }
  .rep-card.rojo { border-left-color: #B00020; }
  .rep-card.verde { border-left-color: #1E6B34; }
  .rep-card-val { font-size: 27px; font-weight: 700; color: #1F3864; line-height: 1.15; }
  .rep-card.rojo .rep-card-val { color: #B00020; }
  .rep-card.verde .rep-card-val { color: #1E6B34; }
  .rep-card-lab { font-size: 12.5px; color: #404040; margin-top: 4px; }
  .rep-statement { font-size: 15px; font-weight: 700; margin: 14px 0 6px 0; }
  .rep-rojo { color: #B00020; }
  .rep-verde { color: #1E6B34; }
  .rep-reg { font-size: 13.5px; margin: 0 0 4px 0; }
  .rep-list { margin: 6px 0 4px 0; padding-left: 22px; font-size: 14.5px; }
  .rep-list li { margin-bottom: 5px; }
  .rep-list-muted { color: #595959; }
  .rep-muted { color: #595959; font-size: 14px; margin: 4px 0; }
  .rep-criteria { background: #F7F9FC; border: 1px solid #D0D7E5; border-radius: 4px;
    padding: 14px 18px; margin-top: 24px; }
  .rep-criteria h3 { font-size: 15px; font-weight: 700; color: #1F3864; margin: 0 0 8px 0; }
  .rep-criteria ul { margin: 0; padding-left: 20px; color: #595959; font-size: 13px; }
  .rep-criteria li { margin-bottom: 3px; }
  .rep-table-wrap { overflow-x: auto; margin-bottom: 4px; }
  .rep-table { width: 100%; border-collapse: collapse; font-size: 12.5px; margin: 6px 0 4px 0; }
  .rep-table th { background: #1F3864; color: #FFFFFF; text-align: left; padding: 8px 8px;
    font-weight: 700; border: 1px solid #1F3864; vertical-align: middle; }
  .rep-table td { padding: 7px 8px; border: 1px solid #D9D9D9; vertical-align: top; }
  .rep-table tbody tr:nth-child(even) td { background-color: #F2F2F2; }
  .rep-rojo-txt { color: #B00020; }
  .rep-verde-txt { color: #1E6B34; }
  .rep-gris-txt { color: #595959; }
  .rep-bold { font-weight: 600; }
  @media (max-width: 700px) {
    .rep-wrap { padding: 18px 16px; }
    .rep-banner { margin: -18px -16px 18px -16px; padding: 18px; }
    .rep-banner h1 { font-size: 23px; }
    .rep-info { grid-template-columns: 1fr; gap: 2px; }
    .rep-label { margin-top: 8px; }
  }
  "
}

.html_tabla <- function(titulos, filas, clases = NULL) {
  encabezado <- htmltools::tags$thead(
    htmltools::tags$tr(lapply(titulos, function(t) htmltools::tags$th(t)))
  )
  cuerpo <- htmltools::tags$tbody(lapply(seq_along(filas), function(i) {
    celdas <- filas[[i]]
    cls <- if (is.null(clases)) rep("", length(celdas)) else clases[[i]]
    htmltools::tags$tr(lapply(seq_along(celdas), function(j) {
      if (nzchar(cls[j])) {
        htmltools::tags$td(class = cls[j], celdas[j])
      } else {
        htmltools::tags$td(celdas[j])
      }
    }))
  }))
  htmltools::tags$div(
    class = "rep-table-wrap",
    htmltools::tags$table(class = "rep-table", encabezado, cuerpo)
  )
}

.html_tarjeta <- function(valor, etiqueta, color) {
  htmltools::tags$div(
    class = paste("rep-card", color),
    htmltools::tags$div(class = "rep-card-val", valor),
    htmltools::tags$div(class = "rep-card-lab", etiqueta)
  )
}

# Genera el reporte web (tagList de htmltools) a partir de analizar_gds()
generar_html_reporte <- function(analisis) {
  res <- analisis$tabla
  archivo <- analisis$archivo
  muestras <- analisis$muestras
  genes <- analisis$genes
  rs <- calcular_resumen(res)

  det <- res[rs$resistencia_presente, , drop = FALSE]
  obs <- res[res$estado %in% c("Otro alelo", "Sin genotipo", "No detectado en el archivo"), , drop = FALSE]

  campo <- function(etiqueta, valor) {
    htmltools::tags$div(
      class = "rep-field",
      htmltools::tags$span(class = "rep-label", paste0(etiqueta, ":")),
      htmltools::tags$span(class = "rep-value", as.character(valor))
    )
  }

  # --- Alelos de resistencia detectados -----------------------------------
  if (nrow(det) > 0) {
    bloque_det <- htmltools::tags$ul(
      class = "rep-list",
      lapply(seq_len(nrow(det)), function(i) {
        d <- det[i, , drop = FALSE]
        htmltools::tags$li(paste0(
          d$gen, " ", d$mutacion, " (", d$cromosoma, ":", .fmt_pos(d$posicion), ")",
          if (length(muestras) > 1) paste0(" [", d$muestra, "]") else "",
          " - ", d$nucleotidos, " - ", d$estado, " - ", d$Tipo_Insecticida
        ))
      })
    )
  } else {
    bloque_det <- htmltools::tags$p(class = "rep-muted", "Ninguno.")
  }

  # --- Observaciones ------------------------------------------------------
  if (nrow(obs) > 0) {
    bloque_obs <- htmltools::tags$ul(
      class = "rep-list rep-list-muted",
      lapply(seq_len(nrow(obs)), function(i) {
        d <- obs[i, , drop = FALSE]
        htmltools::tags$li(paste0(
          d$gen, " ", d$mutacion, " (", d$cromosoma, ":", .fmt_pos(d$posicion), ")",
          if (length(muestras) > 1) paste0(" [", d$muestra, "]") else "",
          ": ", d$estado,
          if (!is.na(d$nucleotidos)) paste0(" (", d$nucleotidos, ")") else "",
          " - ", d$Tipo_Insecticida
        ))
      })
    )
  } else {
    bloque_obs <- htmltools::tags$p(class = "rep-muted", "Sin observaciones adicionales.")
  }

  # --- Tabla resumen por gen ----------------------------------------------
  filas_genes <- lapply(seq_len(nrow(rs$resumen_genes)), function(i) {
    g <- rs$resumen_genes[i, ]
    as.character(c(g$gen, g$evaluados, g$detectados, g$resistencia))
  })
  tabla_genes <- .html_tabla(
    c("Gen", "SNP evaluados", "SNP detectados", "Alelos de resistencia"),
    filas_genes
  )

  # --- Tabla detalle de SNP ------------------------------------------------
  titulos_det <- c(
    "Gen", "Mutación", "Crom.", "Posición", "Insecticida",
    "Muestra", "SNP en archivo", "Alelo(s)", "Estado", "Alelo de resistencia"
  )

  filas_det <- vector("list", nrow(res))
  clases_det <- vector("list", nrow(res))
  for (i in seq_len(nrow(res))) {
    d <- res[i, , drop = FALSE]
    celdas <- c(
      d$gen, d$mutacion, d$cromosoma, .fmt_pos(d$posicion), d$Tipo_Insecticida,
      d$muestra, d$detectado,
      ifelse(is.na(d$nucleotidos), "-", d$nucleotidos),
      d$estado, d$alelo_resistencia
    )
    cls <- rep("", length(celdas))
    cls[length(cls) - 1] <- ifelse(
      d$estado %in% c("Homocigoto resistente", "Heterocigoto"), "rep-rojo-txt",
      ifelse(d$estado == "Ausente", "rep-verde-txt", "rep-gris-txt")
    )
    cls[length(cls)] <- ifelse(
      d$alelo_resistencia == "Presente", "rep-rojo-txt rep-bold",
      ifelse(d$alelo_resistencia == "Ausente", "rep-verde-txt", "rep-gris-txt")
    )
    filas_det[[i]] <- celdas
    clases_det[[i]] <- cls
  }
  tabla_det <- .html_tabla(titulos_det, filas_det, clases_det)

  criterios <- c(
    "Ausente: el genotipo coincide con el alelo de referencia (no hay alelo de resistencia).",
    "Heterocigoto: el genotipo presenta una copia del alelo de resistencia.",
    "Homocigoto resistente: el genotipo presenta dos copias del alelo de resistencia.",
    "Otro alelo: el genotipo no coincide con los alelos ref/alt de la base de datos.",
    "No detectado en el archivo: la posición evaluada no está presente en el archivo GDS.",
    "Sin genotipo: la posición está en el archivo pero no tiene genotipo asignado."
  )

  htmltools::tags$div(
    class = "rep-wrap",
    htmltools::tags$div(
      class = "rep-banner",
      htmltools::tags$h1("Reporte de resistencia a insecticidas"),
      htmltools::tags$p("Análisis de SNP asociados a resistencia en el archivo genotipado")
    ),
    htmltools::tags$h2(class = "rep-sec", "Información del análisis"),
    htmltools::tags$div(
      class = "rep-info",
      campo("Archivo analizado", archivo),
      campo("Muestra(s)", paste(muestras, collapse = ", ")),
      campo("Genes evaluados", paste(genes, collapse = ", ")),
      campo("Variantes totales en el archivo", .fmt_num(analisis$total_variantes)),
      campo("Fecha de generación", format(Sys.time(), "%Y-%m-%d %H:%M"))
    ),
    htmltools::tags$h2(class = "rep-sec", "Resultado global"),
    htmltools::tags$div(
      class = "rep-cards",
      .html_tarjeta(as.character(rs$n_snp), "SNP evaluados", "azul"),
      .html_tarjeta(paste0(rs$n_detectados, "/", rs$n_snp), "SNP detectados", "azul"),
      .html_tarjeta(
        paste0(rs$n_resistencia, "/", rs$n_snp), "Alelos de resistencia",
        if (rs$n_resistencia > 0) "rojo" else "verde"
      ),
      .html_tarjeta(as.character(length(rs$genes_eval)), "Genes evaluados", "azul")
    ),
    htmltools::tags$p(
      class = paste("rep-statement", if (rs$n_resistencia > 0) "rep-rojo" else "rep-verde"),
      if (rs$n_resistencia > 0) {
        "Se detectaron alelos asociados a resistencia a insecticidas en el archivo analizado."
      } else {
        "No se detectaron alelos asociados a resistencia a insecticidas en las posiciones evaluadas."
      }
    ),
    htmltools::tags$p(
      class = "rep-reg",
      paste0(
        "Registros en la base de datos: ", rs$n_registros,
        " | Posiciones únicas evaluadas: ", rs$n_snp,
        " | Posiciones detectadas en el archivo: ", rs$n_detectados,
        " | Genes con resistencia detectada: ",
        if (length(rs$genes_con_resistencia) > 0) {
          paste(rs$genes_con_resistencia, collapse = ", ")
        } else {
          "ninguno"
        }
      )
    ),
    htmltools::tags$h2(class = "rep-sec", "Alelos de resistencia detectados"),
    bloque_det,
    htmltools::tags$h2(class = "rep-sec", "Observaciones"),
    bloque_obs,
    htmltools::tags$div(
      class = "rep-criteria",
      htmltools::tags$h3("Criterios de interpretación"),
      htmltools::tags$ul(lapply(criterios, function(t) htmltools::tags$li(t)))
    ),
    htmltools::tags$h2(class = "rep-sec", "Resumen por gen"),
    tabla_genes,
    htmltools::tags$h2(class = "rep-sec", "Detalle de SNP evaluados"),
    tabla_det
  )
}
