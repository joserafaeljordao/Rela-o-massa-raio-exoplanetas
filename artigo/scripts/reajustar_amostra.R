# Reestima a sequência de modelos do artigo na amostra revisada.
options(warn = 1, scipen = 8)
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "Portuguese_Brazil.utf8"))
library(splines)
task <- commandArgs(trailingOnly = TRUE)[1]
root <- normalizePath("../insumos", winslash = "/")
modeldir <- file.path(root, "modelos_skewt_media_quatro_nos_R")
out <- "resultados_selecionados"
td <- file.path(out, "tabelas")
fits <- file.path(out, "reajustes")
dir.create(fits, showWarnings = FALSE)
source(file.path(modeldir, "funcoes.R"), encoding = "UTF-8")
wc <- function(d, path) write.csv(d, path, row.names = FALSE, fileEncoding = "UTF-8")
fd <- function(id) file.path(fits, paste0(id, ".rds"))
ids <- c("M01", "M02", "M05", "M06", "M07", "M08", "M09", "M10", "M11", "M12", "M13", "M14")

if (task == "dados") {
  raw <- read.csv(file.path(root, "PlanetS_DACE_atual.csv"), fileEncoding = "UTF-8-BOM",
                  check.names = FALSE, colClasses = "character")
  review <- read.csv(file.path(root, "classificacao_objetos.csv"), fileEncoding = "UTF-8")
  stopifnot(nrow(raw) == 958L, !anyDuplicated(raw$planet_name),
            setequal(review$planeta, raw$planet_name[as.numeric(raw$planet_mass) > 13]))
  sel <- !raw$planet_name %in% review$planeta[review$decisao == "excluir"]
  raw <- raw[sel, ]
  wc(raw, file.path(root, "amostra_analitica.csv"))
  d <- data.frame(planet_name = raw$planet_name, host_name = raw$host_name,
                  massa_terra = as.numeric(raw$planet_mass) * 317.828,
                  raio_terra = as.numeric(raw$planet_radius) * 11.209)
  d$log_massa <- log10(d$massa_terra)
  d$log_raio <- log10(d$raio_terra)
  center <- median(d$log_raio)
  d$log_raio_c <- d$log_raio - center
  d$n_planetas_estrela <- as.integer(table(d$host_name)[d$host_name])
  basis <- lapply(2:4, function(k) ns(d$log_raio, df = k + 1L, intercept = FALSE))
  names(basis) <- paste0("k", 2:4)
  d[paste0("ns", 1:4)] <- unname(basis$k3)
  B <- unname(basis$k3)
  L <- cbind(1, d$log_raio_c)
  A <- qr.coef(qr(L), B)
  R <- B - L %*% A
  sv <- svd(R)
  C <- sv$v[, 1:3, drop = FALSE] %*% diag(sqrt(nrow(d)) / sv$d[1:3])
  Z <- cbind(L, R %*% C)
  colnames(Z) <- c("intercepto", "log_raio_c", paste0("curvatura", 1:3))
  stopifnot(nrow(d) == 953L, length(unique(d$host_name)) == 859L, qr(Z)$rank == 5L,
            max(abs(qr.resid(qr(cbind(1, B)), Z))) < 1e-10)
  spec <- list(media = basis$k4, dispersao = list(
    media = list(base = basis$k3, centro_variancia = center), A = A, C = C,
    Z = Z, knots = attr(B, "knots"), boundaries = attr(B, "Boundary.knots")), Z = Z)
  saveRDS(list(basis = basis, spec = spec), file.path(fits, "bases.rds"))
  saveRDS(spec, file.path(modeldir, "objetos_R", "especificacao.rds"))
  wc(d, file.path(modeldir, "tabelas", "dados_utilizados.csv"))
  wc(d, file.path(root, "modelos_variancia_log_R", "tabelas", "dados_utilizados.csv"))
  quit(save = "no")
}

d <- read.csv(file.path(modeldir, "tabelas", "dados_utilizados.csv"), fileEncoding = "UTF-8")
g <- match(d$host_name, unique(d$host_name))
groups <- unname(split(seq_len(nrow(d)), g))
design <- readRDS(file.path(fits, "bases.rds"))
if (task == "criterios") {
  tab <- read.csv(file.path(td, "comparacao_completa_modelos.csv"))
  rows <- match(ids, tab$id)
  stopifnot(!anyNA(rows))
  tab <- tab[rows, ]
  results <- lapply(ids, function(id) readRDS(fd(id)))
  audit <- do.call(rbind, Map(function(id, model) data.frame(id = id, model$audit), ids, results))
  stopifnot(all(audit$max_grad < .03), all(audit$hess_min > 0), all(audit$quadrature_error < 1e-5))
  wc(audit, file.path(fits, "validacao_numerica.csv"))
  tab$k <- lengths(lapply(results, `[[`, "par"))
  tab$logLik_nativa <- vapply(results, `[[`, numeric(1), "logLik")
  tab$logLik_massa <- tab$logLik_nativa -
    ifelse(tab$escala_nativa == "log10", sum(log(d$massa_terra * log(10))), 0)
  tab$fonte <- file.path("resultados_selecionados", "reajustes", paste0(tab$id, ".rds"))
  tab$n <- nrow(d)
  tab$estrelas <- length(groups)
  tab$AIC <- -2 * tab$logLik_massa + 2 * tab$k
  tab$BIC <- -2 * tab$logLik_massa + log(tab$n) * tab$k
  tab$BIC_n_estrelas <- -2 * tab$logLik_massa + log(tab$estrelas) * tab$k
  tab$delta_AIC <- tab$AIC - min(tab$AIC)
  tab$delta_BIC <- tab$BIC - min(tab$BIC)
  tab$melhor_AIC <- tab$delta_AIC == 0
  tab$melhor_BIC <- tab$delta_BIC == 0
  tab$situacao <- ifelse(tab$melhor_AIC, "Melhor AIC", "Reajustado")
  wc(tab, file.path(td, "comparacao_completa_modelos.csv"))
  tests <- matrix(c("M02", "M06", "M02", "M05", "M06", "M07", "M12", "M13"), ncol = 2, byrow = TRUE)
  ind <- match(tests[, 1], ids); alt <- match(tests[, 2], ids)
  lr <- 2 * (tab$logLik_nativa[alt] - tab$logLik_nativa[ind])
  df <- tab$k[alt] - tab$k[ind]
  stopifnot(all(lr > 0), all(df > 0))
  wc(data.frame(nulo = tests[, 1], alternativo = tests[, 2], TRV = lr, gl = df,
                p = pchisq(lr, df, lower.tail = FALSE)), file.path(fits, "TRV.csv"))
  print(tab[, c("id", "logLik_nativa", "AIC", "BIC")])
  quit(save = "no")
}

stopifnot(task %in% ids)
k <- switch(task, M06 = 2L, M07 = 2L, M08 = 3L, M09 = 3L, M10 = 3L,
            M11 = 3L, M12 = 3L, M13 = 3L, M14 = 4L, 0L)
X <- if (k) cbind(1, unname(design$basis[[paste0("k", k)]])) else
  cbind(1, if (task == "M01") d$raio_terra else d$log_raio)
L <- cbind(1, d$log_raio_c)
Z <- if (task %in% c("M13", "M14")) design$spec$Z else
  if (task %in% c("M01", "M02", "M06", "M08")) L[, 1, drop = FALSE] else L
y <- if (task == "M01") d$massa_terra else d$log_massa
units <- if (task == "M01") sd(y) else 1
if (task == "M01") X[, 2] <- X[, 2] / sd(d$raio_terra)
y <- y / units
m <- ncol(X); q <- ncol(Z)
ls <- lm.fit(X, y)
p0 <- c(ls$coefficients, log(sd(ls$residuals) / 3), log(sd(ls$residuals)), rep(0, q - 1))
log_sd <- m + 1L + seq_len(q)
gaussian <- function(p) {
  r <- y - drop(X %*% p[seq_len(m)])
  lsd <- drop(Z %*% p[log_sd])
  w <- exp(-2 * lsd)
  sums <- rowsum(cbind(w, w * r, w * r^2), g, reorder = TRUE)
  inv_tau2 <- exp(-2 * p[m + 1L])
  .5 * (length(y) * log(2 * pi) + 2 * sum(lsd) +
          sum(log1p(sums[, 1] / inv_tau2) + sums[, 3] - sums[, 2]^2 / (inv_tau2 + sums[, 1])))
}
normal_eval <- function(p, nodes, skew = FALSE) {
  beta <- p[seq_len(m)]
  tau <- exp(p[m + 1L])
  scale <- drop(exp(Z %*% p[log_sd]))
  b <- tau * nodes$z
  r <- outer(y - drop(X %*% beta), b, "-")
  if (skew) {
    alpha <- tail(p, 1)
    mm <- sqrt(2 / pi) * alpha / sqrt(1 + alpha^2)
    scale <- scale / sqrt(1 - mm^2)
    z <- r / scale + mm
    log_density <- log(2) + dnorm(z, log = TRUE) + pnorm(alpha * z, log.p = TRUE)
  } else {
    z <- r / scale
    log_density <- dt(z, df = exp(tail(p, 1)), log = TRUE)
  }
  -sum(lse_rows(sweep(rowsum(log_density - log(scale), g, reorder = TRUE), 2,
                      log(nodes$w), "+")))
}
control <- list(iter.max = 500L, eval.max = 1600L, rel.tol = 1e-11, x.tol = 1e-8)
lower <- c(rep(-Inf, m), -12, -12, rep(-10, q - 1))
upper <- c(rep(Inf, m), 10, 10, rep(10, q - 1))
solve_model <- function(starts, fn, gr = NULL) {
  attempts <- lapply(starts, function(start) {
    result <- nlminb(start, fn, gr, lower = lower, upper = upper, control = control)
    print(c(logLik = -result$objective, convergence = result$convergence)); flush.console()
    result
  })
  ok <- Filter(function(x) x$convergence == 0L, attempts)
  if (!length(ok)) ok <- attempts
  ok[[which.min(vapply(ok, `[[`, numeric(1), "objective"))]]
}
if (task %in% ids[1:7]) {
  op <- solve_model(list(p0), gaussian)
  fn <- gaussian
  gr <- NULL
  error <- 0
  if (task == "M02") {
    fit_m02 <- glmmTMB::glmmTMB(log_massa ~ log_raio + (1 | host_name), data = d)
    stopifnot(abs(as.numeric(logLik(fit_m02)) + op$objective) < 1e-5)
    base <- file.path(root, "modelos_variancia_log_R")
    saveRDS(fit_m02, file.path(base, "objetos_R", "modelo_constante.rds"))
    xx <- seq(min(d$log_raio), max(d$log_raio), length.out = 200)
    beta <- glmmTMB::fixef(fit_m02)$cond
    wc(data.frame(log_raio = xx, mediana_massa_b_zero = 10^(beta[1] + beta[2] * xx)),
       file.path(base, "tabelas", "curvas_constante.csv"))
  }
} else {
  quadrature <- function(n) {
    nodes <- gl(n)
    nodes$z <- 8 * nodes$z
    nodes$w <- 8 * nodes$w * dnorm(nodes$z)
    nodes
  }
  skewt <- task %in% c("M12", "M13", "M14")
  engine <- if (skewt) st_engine else function(nodes)
    list(fn = function(p) normal_eval(p, nodes, skew = task == "M11"), gr = NULL)
  seeds <- readRDS(file.path(root, "inicios_ajuste.rds"))
  seed <- seeds[[task]]
  old_mu <- drop(seed$X %*% seed$p[seq_len(m)])
  old_disp <- drop(seed$Z %*% seed$p[log_sd])
  p0 <- seed$p
  p0[seq_len(m)] <- lm.fit(X, old_mu)$coefficients
  p0[log_sd] <- lm.fit(Z, old_disp)$coefficients
  shape <- if (skewt) c(-30, -10) else if (task == "M11") -30 else -5
  lower <- c(lower, shape)
  upper <- c(upper, if (skewt) c(30, log(1e5 - 2)) else if (task == "M11") 30 else log(1e5))
  comparison <- p0
  comparison[length(comparison)] <- if (task == "M11") 1.4 else log(10)
  motor <- engine(quadrature(112))
  op <- solve_model(list(p0, comparison), motor$fn, motor$gr)
  for (n in c(192L, 320L, 512L)) {
    fine <- engine(quadrature(n))
    error <- abs(fine$fn(op$par) - motor$fn(op$par))
    if (error < 1e-6) break
    motor <- fine
    op <- solve_model(list(op$par), motor$fn, motor$gr)
  }
  fn <- fine$fn
  gr <- fine$gr
}
H <- optimHess(op$par, fn, gr, control = list(ndeps = rep(5e-5, length(op$par))))
gradient <- if (is.null(gr)) numDeriv::grad(fn, op$par) else gr(op$par)
min_ev <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
loglik <- -fn(op$par) - length(y) * log(units)
if (task == "M14") {
  exact <- st_independent(op$par)
  stopifnot(abs(loglik - exact$logLik) < 1e-5)
  loglik <- exact$logLik
}
if (task == "M02") loglik <- as.numeric(logLik(fit_m02))
audit <- list(convergence = op$convergence, max_grad = max(abs(gradient)),
              hess_min = min_ev, quadrature_error = error)
print(audit)
stopifnot(audit$max_grad < .03, min_ev > 0, error < 1e-5)
fit <- list(par = op$par, covariance = solve(H), logLik = loglik, k = length(op$par),
            q = q, numero_nos_media = k, audit = audit)
if (task == "M01") {
  transform <- diag(c(units, units / sd(d$raio_terra), 1, 1))
  fit$par <- drop(transform %*% fit$par) + c(0, 0, log(units), log(units))
  fit$covariance <- transform %*% fit$covariance %*% transform
}
saveRDS(fit, fd(task))
if (task == "M14") {
  saveRDS(fit, file.path(modeldir, "objetos_R", "modelo_final.rds"))
  saveRDS(list(modelo = fit, especificacao = design$spec),
          file.path(out, "objetos_R", "modelo_e_especificacao.rds"))
}
