# Aula 5: regressão filogenética (PGLS), diagnóstico, ANOVA/ANCOVA
# filogenéticas, GLM filogenético, matrizes por regime e incerteza.
library(nlme)
source(here::here("R/aula03_base.R"))   # anolis(), lambda_arvore(), vcv_ou_arvore(), sim_mvn()

#' Dados dos Anolis para os modelos (log SVL, log membro posterior, lamelas)
anolis_dados <- function() {
  an <- anolis(); tr <- an$arvore
  data(anole.data, package = "phytools", envir = environment())
  d <- data.frame(sp = tr$tip.label,
                  svl = anole.data[tr$tip.label, "SVL"],
                  hll = anole.data[tr$tip.label, "HLL"],
                  lam = round(exp(anole.data[tr$tip.label, "LAM"])),
                  eco = factor(an$ecomorfo, levels = c("TG", "Tr", "TC", "GB", "CG", "Tw")))
  rownames(d) <- d$sp
  list(arvore = tr, dados = d)
}

#' Os modelos dos Anolis usados nos slides
modelos_anolis <- function() {
  a <- anolis_dados(); d <- a$dados; tr <- a$arvore
  ols  <- lm(hll ~ svl, d)
  pgls <- gls(hll ~ svl, d, correlation = corPagel(1, tr, form = ~sp), method = "ML")
  bm   <- gls(hll ~ svl, d, correlation = corBrownian(1, tr, form = ~sp))
  d$res <- resid(bm)
  list(arvore = tr, dados = d, ols = ols, pgls = pgls, bm = bm,
       lambda = as.numeric(pgls$modelStruct$corStruct))
}

#' Relembrando o OLS: dispersão com a reta e os resíduos
fig_ols <- function(seed = 41) {
  set.seed(seed)
  d <- tibble(x = runif(14, 1, 10)) |> mutate(y = 2 + .8 * x + rnorm(14, 0, 1.2))
  m <- lm(y ~ x, d); d$yh <- fitted(m)
  i <- which.max(abs(resid(m)))
  ggplot(d, aes(x, y)) +
    geom_segment(aes(xend = x, yend = yh), colour = cores[["ferrugem"]], linewidth = .7) +
    geom_abline(intercept = coef(m)[1], slope = coef(m)[2], colour = cores[["accent"]], linewidth = 1.2) +
    geom_point(size = 4, shape = 21, fill = cores[["verde"]], colour = "white", stroke = .8) +
    annotate("text", x = d$x[i] + .25, y = (d$y[i] + d$yh[i]) / 2, label = "e[i]", parse = TRUE,
             colour = cores[["ferrugem"]], size = 7, hjust = 0) +
    annotate("text", x = 1.3, y = max(d$y), hjust = 0, size = 7, colour = cores[["accent"]],
             label = "y[i] == b[0] + b[1] * x[i] + e[i]", parse = TRUE) +
    labs(x = "x", y = "y") + tema_aula(17, conceitual = TRUE)
}

#' GLS passo a passo na árvore-guia (B ~ A)
gls_passos <- function() {
  tr <- arvore_guia(); a <- atributos_guia()
  X <- cbind(1, a$A); y <- a$B
  C <- ape::vcv(tr)[a$sp, a$sp]; Ci <- solve(C)
  b_gls <- solve(t(X) %*% Ci %*% X, t(X) %*% Ci %*% y)
  b_ols <- solve(t(X) %*% X, t(X) %*% y)
  list(b_gls = as.numeric(b_gls), b_ols = as.numeric(b_ols))
}
fig_ols_gls <- function() {
  a <- atributos_guia() |> mutate(clado = ifelse(sp %in% paste0("sp", 1:4), "sp1–sp4", "sp5–sp7"))
  g <- gls_passos()
  ggplot(a, aes(A, B)) +
    geom_abline(intercept = g$b_ols[1], slope = g$b_ols[2], colour = cores[["ferrugem"]], linewidth = 1.2) +
    geom_abline(intercept = g$b_gls[1], slope = g$b_gls[2], colour = cores[["accent"]], linewidth = 1.2) +
    geom_point(aes(fill = clado), size = 5, shape = 21, colour = "white", stroke = .8) +
    geom_text(aes(label = sp), vjust = -1.1, size = 5) +
    scale_fill_manual(values = cores_linhagem[c(1, 3)], name = NULL) +
    scale_y_continuous(expand = expansion(mult = .15)) +
    labs(x = "atributo A", y = "atributo B") + tema_aula(17)
}

#' A inclinação depende do modelo evolutivo em C (ideia de Mazel et al. 2016)
fig_modelos_C <- function() {
  m <- modelos_anolis(); d <- m$dados; tr <- m$arvore
  fit <- function(V, nome) {
    Vi <- solve(V[d$sp, d$sp]); X <- cbind(1, d$svl)
    b <- solve(t(X) %*% Vi %*% X, t(X) %*% Vi %*% d$hll)
    tibble(modelo = nome, b0 = b[1], b1 = b[2])
  }
  r <- bind_rows(
    fit(diag(nrow(d)) |> `dimnames<-`(list(d$sp, d$sp)), "OLS (estrela)"),
    fit(ape::vcv(tr), "BM"),
    fit(ape::vcv(lambda_arvore(tr, .5)), "λ = 0,5"),
    fit(vcv_ou_arvore(tr, 5), "OU, α = 5")) |>
    mutate(modelo = factor(modelo, levels = modelo))
  ggplot(d, aes(svl, hll)) +
    geom_point(colour = cores[["texto"]], alpha = .45, size = 2.8) +
    geom_abline(data = r, aes(intercept = b0, slope = b1, colour = modelo), linewidth = 1.1) +
    scale_colour_manual(values = cores_linhagem[c(2, 1, 3, 4)],
                        labels = paste0(r$modelo, ": ", num(r$b1, 3)), name = "inclinação") +
    labs(x = "log SVL", y = "log membro posterior") + tema_aula(16) +
    theme(legend.position = "right")
}

#' Sinal nas variáveis × nos resíduos (ideia de Revell 2010)
sinal_residuos <- function(seed = 42) {
  an <- anolis(); tr <- an$arvore
  set.seed(seed)
  x <- phytools::fastBM(tr, sig2 = 1)[tr$tip.label]
  e <- setNames(rnorm(length(x), 0, .3), names(x))       # resíduos sem sinal
  y <- 1 + 1.2 * x + e
  r <- resid(lm(y ~ x))
  list(x = x, y = y, e = r, tr = tr,
       Kx = as.numeric(phytools::phylosig(tr, x)), Ky = as.numeric(phytools::phylosig(tr, y)),
       Ke = as.numeric(phytools::phylosig(tr, resid(lm(y ~ x)))),
       lambda_res = phytools::phylosig(tr, r, method = "lambda")$lambda)
}
fig_sinal_residuos <- function(s = sinal_residuos()) {
  d <- bind_rows(tibble(qual = "X", K = s$Kx), tibble(qual = "Y", K = s$Ky),
                 tibble(qual = "resíduos de Y ~ X", K = s$Ke)) |>
    mutate(qual = factor(qual, levels = qual))
  ggplot(d, aes(qual, K, fill = qual)) +
    geom_col(width = .6) +
    geom_hline(yintercept = 1, linetype = "22") +
    geom_text(aes(label = num(K)), vjust = -.5, size = 6.5, fontface = "bold") +
    scale_fill_manual(values = c(cores[["accent"]], cores[["accent"]], cores[["ferrugem"]]), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, .15))) +
    labs(x = NULL, y = "K de Blomberg") + tema_aula(17)
}

#' Anolis: OLS × PGLS com λ
fig_anolis_pgls <- function(m = modelos_anolis()) {
  d <- m$dados
  ggplot(d, aes(svl, hll)) +
    geom_abline(intercept = coef(m$ols)[1], slope = coef(m$ols)[2], colour = cores[["ferrugem"]], linewidth = 1.1, linetype = "22") +
    geom_abline(intercept = coef(m$pgls)[1], slope = coef(m$pgls)[2], colour = cores[["accent"]], linewidth = 1.3) +
    geom_point(aes(fill = eco), size = 3.5, shape = 21, colour = "white", stroke = .5) +
    scale_fill_manual(values = cores_linhagem[1:6], name = "ecomorfo") +
    labs(x = "log SVL", y = "log membro posterior") + tema_aula(16) +
    theme(legend.position = "right")
}

#' Diagnóstico do PGLS com resíduos normalizados
fig_diagnostico <- function(m = modelos_anolis()) {
  d <- tibble(aj = fitted(m$pgls), rn = resid(m$pgls, type = "normalized"), svl = m$dados$svl)
  base <- tema_aula(14)
  g1 <- ggplot(d, aes(aj, rn)) + geom_hline(yintercept = 0, colour = cores[["neutro"]]) +
    geom_point(colour = cores[["accent"]], size = 2.5) + labs(x = "valores ajustados", y = "resíduos normalizados") + base
  g2 <- ggplot(d, aes(sample = rn)) + stat_qq(colour = cores[["accent"]], size = 2.5) + stat_qq_line(colour = cores[["ferrugem"]]) +
    labs(x = "quantis teóricos", y = "quantis dos resíduos") + base
  g3 <- ggplot(d, aes(rn)) + geom_histogram(bins = 15, fill = cores[["accent"]], colour = cores[["papel"]]) +
    labs(x = "resíduos normalizados", y = "frequência") + base
  g4 <- ggplot(d, aes(svl, rn)) + geom_hline(yintercept = 0, colour = cores[["neutro"]]) +
    geom_point(colour = cores[["accent"]], size = 2.5) + labs(x = "log SVL", y = "resíduos normalizados") + base
  (g1 | g2 | g3 | g4)
}

#' Análise de sensibilidade do PGLS dos Anolis com o sensiPhy
#'
#' (Paterno et al. 2018; versão 0.8.5, retirada do CRAN em 2026, instalada do
#' arquivo): espécies influentes (`influ_phylm`, retira uma de cada vez) e
#' amostragem (`samp_phylm`, retira 10–50% das espécies ao acaso). PGLS com
#' λ (`phylolm`), como no bloco 3.
sensibilidade_anolis <- function(nrep = 200, seed = 48) {
  a <- anolis_dados(); d <- a$dados
  inf <- sensiPhy::influ_phylm(hll ~ svl, d, a$arvore, model = "lambda", track = FALSE)
  set.seed(seed)   # samp_phylm sorteia as espécies retiradas com sample()
  smp <- sensiPhy::samp_phylm(hll ~ svl, d, a$arvore, n.sim = nrep, model = "lambda", track = FALSE)
  e <- inf$sensi.estimates
  list(b0 = inf$full.model.estimates$coef["svl", "Estimate"],
       influ = tibble(sp = e$species, b = e$estimate, dif = e$DIFestimate, sdif = e$sDIFestimate,
                      influente = e$species %in% inf$influential.species$influ.sp.estimate),
       samp = tibble(prop = smp$sensi.estimates$n.percent / 100, b = smp$sensi.estimates$estimate,
                     p = smp$sensi.estimates$pval.estimate),
       sinal = smp$sign.analysis, n = nrow(d), nrep = nrep)
}
fig_sensibilidade <- function(s = sensibilidade_anolis()) {
  base <- tema_aula(15)
  inf <- s$influ |> arrange(dif) |> mutate(ordem = row_number())
  # pontos quase sobrepostos (garmani e opalinus) ganham um rótulo só
  rot <- filter(inf, influente) |> group_by(g = round(b, 3)) |>
    summarise(ordem = min(ordem), b = first(b), dif = first(dif),
              lab = paste0("A. ", sp, collapse = " e "), .groups = "drop")
  g1 <- ggplot(inf, aes(ordem, b)) +
    geom_hline(yintercept = s$b0, colour = cores[["ferrugem"]], linewidth = 1) +
    geom_point(aes(colour = influente), size = 2.6) +
    geom_text(data = rot, aes(label = lab), size = 4.3, fontface = "italic",
              hjust = ifelse(rot$dif > 0, 1.1, -.1), colour = cores[["texto"]]) +
    scale_colour_manual(values = c(`FALSE` = cores[["accent"]], `TRUE` = cores[["texto"]]), guide = "none") +
    labs(x = "espécie retirada (ordenadas)", y = "inclinação", title = "espécies influentes") + base
  g2 <- ggplot(s$samp, aes(factor(paste0(100 * prop, "%"), levels = paste0(100 * sort(unique(prop)), "%")), b)) +
    geom_hline(yintercept = s$b0, colour = cores[["ferrugem"]], linewidth = 1) +
    geom_violin(fill = cores[["accent"]], colour = NA, alpha = .75) +
    labs(x = "espécies retiradas ao acaso", y = "inclinação", title = "amostragem") + base
  (g1 | g2) + patchwork::plot_layout(widths = c(1.15, 1))
}

#' Adequação do PGLS dos Anolis com o arbutus (Pennell et al. 2015)
#'
#' Seis estatísticas dos contrastes da árvore "unitária" (reescalada pelo
#' modelo ajustado), observadas contra `nsim` simulações sob o próprio modelo.
#' arbutus 0.1.2 (só no GitHub, mwpennell/arbutus). Dois contornos:
#' - `check_pic_stat()` usa `any(x == "" || ...)`, que dá erro no R >= 4.3;
#'   trocamos por uma cópia com a mesma lógica, vetorizada;
#' - os resíduos do gls precisam de nomes: os rótulos da árvore dos Anolis
#'   carregam um atributo `names`, que tiramos antes de ajustar.
adequacao_anolis <- function(nsim = 1000, seed = 49) {
  chk <- function(stats) {
    if (is.null(stats)) stats <- arbutus::default_pic_stat()
    else if (!is.list(stats) || is.null(names(stats)) || length(stats) == 0 || any(names(stats) == ""))
      stop("'stats' must be a named list with at least one element")
    else if (!all(sapply(stats, is.function))) stop("All elements of stats must be functions")
    stats
  }
  utils::assignInNamespace("check_pic_stat", chk, "arbutus")
  a <- anolis_dados(); tr <- a$arvore; d <- a$dados
  tr$tip.label <- unname(tr$tip.label); d$sp <- unname(d$sp); rownames(d) <- d$sp
  pg <- gls(hll ~ svl, d, correlation = corPagel(1, tr, form = ~sp), method = "ML")
  set.seed(seed)
  x <- arbutus::arbutus(pg, nsim = nsim)
  list(p = x$p.values, obs = x$obs, sim = x$sim, nsim = nsim)
}
fig_adequacao <- function(a = adequacao_anolis()) {
  rot <- c(m.sig = "m.sig: taxa média", c.var = "c.var: variação das taxas",
           s.var = "s.var: contraste × variância", s.asr = "s.asr: contraste × ancestral",
           s.hgt = "s.hgt: contraste × altura do nó", d.cdf = "d.cdf: normalidade")
  et <- function(k) factor(rot[k], levels = rot)
  sim <- tidyr::pivot_longer(a$sim, everything(), names_to = "k") |> mutate(k = et(k))
  obs <- tibble(k = names(a$obs), v = unlist(a$obs), p = a$p[names(a$obs)]) |>
    mutate(falha = p < .05, rotp = ifelse(p < .001, "P < 0,001", paste0("P = ", num(p, 3))))
  # rótulo do lado oposto ao valor observado; folga para a linha não colar na borda
  lim <- sim |> mutate(k = names(rot)[as.integer(k)]) |> group_by(k) |>
    summarise(med = median(value), lo = min(value), hi = max(value), .groups = "drop")
  obs <- left_join(obs, lim, by = "k") |>
    mutate(direita = v < med, x_rot = ifelse(direita, Inf, -Inf), hj = ifelse(direita, 1.05, -.05),
           folga = v + sign(v - med) * .08 * (pmax(hi, v) - pmin(lo, v)), k = et(k))
  ggplot(sim, aes(value)) +
    geom_blank(data = obs, aes(x = folga)) +
    geom_histogram(bins = 30, fill = cores[["neutro"]], colour = cores[["papel"]]) +
    geom_vline(data = obs, aes(xintercept = v, colour = falha), linewidth = 1.2) +
    geom_text(data = obs, aes(x = x_rot, y = Inf, label = rotp, colour = falha, hjust = hj), vjust = 1.4, size = 4.6) +
    scale_colour_manual(values = c(`FALSE` = cores[["accent"]], `TRUE` = cores[["ferrugem"]]), guide = "none") +
    facet_wrap(~k, nrow = 2, scales = "free") +
    labs(x = "valor da estatística (cinza: simulado sob o modelo; linha: observado)", y = NULL) +
    tema_aula(14) + theme(axis.text.y = element_blank(), strip.text = element_text(size = 14, hjust = 0))
}

#' Membro posterior relativo (resíduo do PGLS sob BM) por ecomorfo
fig_ecomorfos <- function(m = modelos_anolis()) {
  d <- m$dados
  ggplot(d, aes(eco, res, colour = eco)) +
    geom_hline(yintercept = 0, colour = cores[["neutro"]]) +
    geom_jitter(width = .15, size = 3, alpha = .8) +
    stat_summary(fun = mean, geom = "crossbar", width = .5, colour = cores[["texto"]]) +
    scale_colour_manual(values = cores_linhagem[1:6], guide = "none") +
    scale_x_discrete(labels = c(TG = "TG\ntrunk-ground", Tr = "Tr\ntrunk", TC = "TC\ntrunk-crown",
                                GB = "GB\ngrass-bush", CG = "CG\ncrown-giant", Tw = "Tw\ntwig")) +
    labs(x = NULL, y = "membro posterior relativo") + tema_aula(15)
}

#' ANOVA filogenética por simulação (Garland et al. 1993)
anova_filo <- function(m = modelos_anolis(), nsim = 999, seed = 43) {
  d <- m$dados
  set.seed(seed)
  r <- phytools::phylANOVA(m$arvore, setNames(d$eco, d$sp), setNames(d$res, d$sp), nsim = nsim)
  # F nulo, simulado sob BM com a taxa estimada (como no phylANOVA)
  s2 <- mean(ape::pic(setNames(d$res, d$sp), m$arvore)^2)
  Fnulo <- replicate(nsim, {
    y <- phytools::fastBM(m$arvore, sig2 = s2)[d$sp]
    summary(aov(y ~ d$eco))[[1]][1, "F value"]
  })
  list(F = r$F, p = r$Pf, Fnulo = Fnulo, Fcomum = summary(aov(d$res ~ d$eco))[[1]][1, "Pr(>F)"])
}
fig_anova_filo <- function(a = anova_filo()) {
  ggplot(tibble(F = a$Fnulo), aes(F)) +
    geom_histogram(bins = 50, fill = cores[["neutro"]], colour = cores[["papel"]]) +
    geom_vline(xintercept = a$F, colour = cores[["ferrugem"]], linewidth = 1.3) +
    geom_vline(xintercept = qf(.95, 5, 76), colour = cores[["texto"]], linetype = "22") +
    annotate("text", x = a$F, y = Inf, vjust = 1.5, hjust = 1.05, size = 5.5, colour = cores[["ferrugem"]],
             label = paste0("F observado = ", num(a$F, 1))) +
    annotate("text", x = qf(.95, 5, 76), y = Inf, vjust = 3.5, hjust = -.05, size = 5,
             label = "F crítico da ANOVA comum") +
    labs(x = "F simulado sob BM (999 simulações)", y = "frequência") + tema_aula(16)
}

#' GLM filogenético: logística e Poisson (phylolm::phyloglm)
glm_filo <- function(m = modelos_anolis()) {
  d <- m$dados; d$tg <- as.integer(d$eco == "TG"); d$res_z <- as.numeric(scale(d$res))
  lg <- phylolm::phyloglm(tg ~ res_z, data = d, phy = m$arvore, method = "logistic_MPLE")
  po <- phylolm::phyloglm(lam ~ svl, data = d, phy = m$arvore, method = "poisson_GEE")
  list(d = d, lg = lg, po = po)
}
fig_glm_filo <- function(g = glm_filo()) {
  d <- g$d
  cl <- coef(g$lg); cp <- coef(g$po)
  xs <- seq(min(d$res_z), max(d$res_z), length.out = 100)
  sv <- seq(min(d$svl), max(d$svl), length.out = 100)
  g1 <- ggplot(d, aes(res_z, tg)) +
    geom_point(colour = cores[["accent"]], size = 3, alpha = .7, position = position_jitter(height = .03, seed = 1)) +
    geom_line(data = tibble(res_z = xs, tg = plogis(cl[1] + cl[2] * xs)), colour = cores[["ferrugem"]], linewidth = 1.3) +
    scale_y_continuous(breaks = c(0, 1), labels = c("outro", "trunk-ground")) +
    labs(title = "Logística", x = "membro posterior relativo (desvios padrão)", y = NULL) + tema_aula(15)
  g2 <- ggplot(d, aes(svl, lam)) +
    geom_point(colour = cores[["accent"]], size = 3, alpha = .7) +
    geom_line(data = tibble(svl = sv, lam = exp(cp[1] + cp[2] * sv)), colour = cores[["ferrugem"]], linewidth = 1.3) +
    labs(title = "Poisson", x = "log SVL", y = "número de lamelas") + tema_aula(15)
  g1 + g2
}

#' Centrarchidae: árvore com os regimes e dispersão por regime
fig_sunfish <- function() {
  data(sunfish.tree, package = "phytools", envir = environment())
  data(sunfish.data, package = "phytools", envir = environment())
  tr <- sunfish.tree
  reg <- sapply(tr$maps, \(mp) names(mp)[which.max(mp)])          # regime predominante de cada ramo
  cor_r <- ifelse(reg == "pisc", cores[["ferrugem"]], cores[["accent"]])
  tr2 <- tr; class(tr2) <- "phylo"; tr2$maps <- NULL; tr2$mapped.edge <- NULL
  tr2$tip.label <- gsub("_", " ", tr2$tip.label)
  arv <- plot_arvore(tr2, cor_ramo = cor_r, base = 3.8, folga = .6)
  d <- sunfish.data |> tibble::rownames_to_column("sp") |>
    mutate(regime = ifelse(feeding.mode == "pisc", "piscívoros", "não piscívoros"))
  disp <- ggplot(d, aes(buccal.length, gape.width, fill = regime)) +
    geom_point(size = 4, shape = 21, colour = "white", stroke = .6) +
    scale_fill_manual(values = c(cores[["accent"]], cores[["ferrugem"]]), name = NULL) +
    labs(x = "comprimento bucal (corrigido pelo tamanho)", y = "abertura da boca (corrigida)") + tema_aula(15)
  arv + disp + plot_layout(widths = c(1.1, 1))
}
evol_vcv_sunfish <- function() {
  data(sunfish.tree, package = "phytools", envir = environment())
  data(sunfish.data, package = "phytools", envir = environment())
  phytools::evol.vcv(sunfish.tree, as.matrix(sunfish.data[, c("gape.width", "buccal.length")]))
}

#' Regressão filogeneticamente ponderada (PWR; Davies et al. 2019): um GLS
#' local para cada espécie focal, com as outras espécies pesadas por um
#' núcleo gaussiano da distância patrística, w = exp(-d² / 2h²).
#' Inclinação local: (X' A X)⁻¹ X' A y, com A = W^½ C⁻¹ W^½ (BM).
#' A largura de banda h sai de uma validação cruzada deixando uma espécie
#' de fora (soma dos quadrados dos erros de predição), numa grade fixa.
pwr_anolis <- function(grade = seq(.3, 1.5, .05)) {
  m <- modelos_anolis(); d <- m$dados; tr <- m$arvore
  C  <- ape::vcv(tr)[d$sp, d$sp]; Ci <- chol2inv(chol(C))
  D  <- ape::cophenetic.phylo(tr)[d$sp, d$sp]
  X  <- cbind(1, d$svl); y <- d$hll
  local <- function(h, i, sem_focal = FALSE) {
    w <- exp(-.5 * (D[i, ] / h)^2); if (sem_focal) w[i] <- 0
    sw <- sqrt(w); A <- sw * t(sw * Ci)
    drop(solve(t(X) %*% A %*% X, t(X) %*% A %*% y))
  }
  cv <- sapply(grade, \(h) sum(sapply(seq_along(y), \(i) (y[i] - sum(X[i, ] * local(h, i, TRUE)))^2)))
  h  <- grade[which.min(cv)]
  b  <- t(sapply(seq_along(y), \(i) local(h, i)))
  d$b_local <- b[, 2]
  list(arvore = tr, dados = d, h = h, cv = tibble(h = grade, cv = cv),
       b_global = unname(coef(m$bm)[2]), alt = max(D) / 2)
}
fig_pwr <- function(p = pwr_anolis()) {
  d <- p$dados; tr <- p$arvore
  esc <- scale_fill_gradient2(low = cores[["accent"]], mid = "#f2ede2", high = cores[["ferrugem"]],
                              midpoint = p$b_global, name = "inclinação\nlocal")
  cd <- coord_arvore(tr)
  pts <- filter(cd$nos, ponta) |> mutate(b = d[rotulo, "b_local"])
  arv <- plot_arvore(tr, larg = .45, rotulos = FALSE) +
    geom_point(data = pts, aes(x + .03, y, fill = b), shape = 21, size = 2.6, colour = "grey35", stroke = .25) +
    esc + theme(legend.position = "none")
  dsp <- ggplot(d, aes(eco, b_local)) +
    geom_hline(yintercept = p$b_global, colour = cores[["texto"]], linewidth = .9, linetype = "22") +
    geom_point(aes(fill = b_local), position = position_jitter(width = .15, height = 0, seed = 45), shape = 21, size = 3.6, colour = "grey35", stroke = .3) +
    annotate("text", x = 6.5, y = p$b_global, label = "PGLS global", vjust = -.6, hjust = 1, size = 5, colour = cores[["texto"]]) +
    esc + labs(x = "ecomorfo", y = "inclinação local (membro × SVL)") + tema_aula(15) +
    theme(legend.position = "right")
  arv + dsp + plot_layout(widths = c(1, 1.25))
}

#' Erro tipo I do PGLS com taxas heterogêneas (desenho de Mazel et al. 2016,
#' em escala menor): árvore de Yule com 128 espécies e altura 1; o clado 2
#' (o de tamanho mais próximo de n/2) evolui com σ² = r, o clado 1 com σ² = 1.
#' X e Y simulados independentes (β = 0) sob esse mesmo BM heterogêneo.
#' Métodos: OLS; PGLS com λ global (ML); PGLS com a C verdadeira; PGLS
#' corrigido (uma mudança de taxa estimada nos resíduos do OLS, por ML e
#' AICc, como o trait MEDUSA do artigo; o artigo usa o auteur, Bayesiano)
#' e a combinação (o maior P entre λ global e corrigido; ter Braak et al. 2012).
mazel_sim <- function(r = c(1, 3/4, 1/2, 1/4, 1/10, 1/100, 1/1000), nsim = 500,
                      n = 128, min_clado = 8, seed = 46) {
  set.seed(seed)
  tr <- phytools::pbtree(n = n, scale = 1)
  desc <- function(no) {          # arestas abaixo de um nó, incluindo a que chega nele
    e <- which(tr$edge[, 2] == no); fila <- no
    while (length(fila)) { f <- fila[1]; fila <- fila[-1]; k <- which(tr$edge[, 1] == f); e <- c(e, k); fila <- c(fila, tr$edge[k, 2]) }
    e
  }
  # parte da C devida às arestas de cada clado: C = Σ comprimento × (pontas abaixo)(pontas abaixo)'
  pontas <- function(no) { if (no <= n) return(no); match(ape::extract.clade(tr, no)$tip.label, tr$tip.label) }
  S_clado <- function(no) {
    S <- matrix(0, n, n)
    for (e in desc(no)) { p <- pontas(tr$edge[e, 2]); S[p, p] <- S[p, p] + tr$edge.length[e] }
    S
  }
  C1 <- ape::vcv(tr)
  # clado 2: o clado com tamanho mais próximo de metade da árvore (no artigo,
  # a mudança fica perto da raiz e separa dois clados grandes)
  todos <- (n + 2):(n + tr$Nnode)
  clado2 <- todos[which.min(abs(sapply(todos, \(k) length(pontas(k))) - n / 2))]; S2 <- S_clado(clado2)
  # candidatos à mudança de taxa (nós com pelo menos min_clado pontas)
  nos <- (n + 2):(n + tr$Nnode)
  nos <- nos[sapply(nos, \(k) length(pontas(k)) >= min_clado)]
  S_cand <- lapply(nos, S_clado)

  X1 <- matrix(1, n, 1)
  gls_p <- function(C, x, y, gl_extra = 0) {
    R <- chol(C); Xm <- backsolve(R, cbind(1, x), transpose = TRUE); ym <- backsolve(R, y, transpose = TRUE)
    f <- lm.fit(Xm, ym); s2 <- sum(f$residuals^2) / (n - 2 - gl_extra)
    se <- sqrt(s2 * chol2inv(qr.R(f$qr))[2, 2]); 2 * pt(-abs(f$coefficients[2] / se), n - 2 - gl_extra)
  }
  logL_C <- function(C, e) {              # log L perfilado (média e σ² por GLS/ML)
    R <- chol(C); em <- backsolve(R, e, transpose = TRUE); um <- backsolve(R, X1, transpose = TRUE)
    res <- em - um * sum(um * em) / sum(um^2)
    -n / 2 * log(sum(res^2) / n) - sum(log(diag(R)))
  }
  aicc <- function(ll, k) -2 * ll + 2 * k + 2 * k * (k + 1) / (n - k - 1)
  lambda_C <- function(l) { C <- C1 * l; diag(C) <- diag(C1); C }

  purrr::map_dfr(r, \(ri) {
    Cv <- C1 + (ri - 1) * S2; Rv <- chol(Cv)
    p <- t(replicate(nsim, {
      x <- drop(crossprod(Rv, rnorm(n))); y <- drop(crossprod(Rv, rnorm(n)))
      p_ols <- summary(lm(y ~ x))$coefficients[2, 4]
      e <- resid(lm(y ~ x))
      # λ global por ML nos resíduos do modelo (perfil de y ~ x)
      ll_lam <- function(l) { C <- lambda_C(l); R <- chol(C); Xm <- backsolve(R, cbind(1, x), transpose = TRUE)
        ym <- backsolve(R, y, transpose = TRUE); -n / 2 * log(sum(lm.fit(Xm, ym)$residuals^2) / n) - sum(log(diag(R))) }
      lam <- optimize(ll_lam, c(0, 1), maximum = TRUE)$maximum
      p_lam <- unname(gls_p(lambda_C(lam), x, y, 1))
      p_vcv <- unname(gls_p(Cv, x, y))
      # uma mudança de taxa nos resíduos do OLS, escolhida por AICc
      ll0 <- logL_C(C1, e)
      fits <- sapply(S_cand, \(S) optimize(\(lr) logL_C(C1 + (exp(lr) - 1) * S, e), c(-9, 9), maximum = TRUE)[c("maximum", "objective")] |> unlist())
      best <- which.max(fits[2, ])
      Cc <- if (aicc(fits[2, best], 4) < aicc(ll0, 2)) C1 + (exp(fits[1, best]) - 1) * S_cand[[best]] else C1
      p_cor <- unname(gls_p(Cc, x, y))
      c(OLS = p_ols, lambda = p_lam, vcv = p_vcv, corrigido = p_cor, combinacao = max(p_lam, p_cor))
    }))
    tibble::tibble(r = ri, metodo = colnames(p), erro_I = colMeans(p < .05))
  }) |> dplyr::mutate(log_razao = log(1 / r)) |>
    (\(d) list(res = d, arvore = tr, clado2 = clado2, desc2 = desc(clado2), nsim = nsim, n = n))()
}

fig_mazel <- function(m, metodos = c("OLS", "lambda", "vcv")) {
  rot <- c(OLS = "OLS", lambda = "PGLS com λ global", vcv = "PGLS com a C verdadeira",
           corrigido = "PGLS corrigido", combinacao = "combinação (maior P)")
  cor <- c(OLS = cores[["ferrugem"]], lambda = cores[["accent"]], vcv = cores[["texto"]],
           corrigido = cores_linhagem[3], combinacao = cores_linhagem[4])
  d <- dplyr::filter(m$res, metodo %in% metodos) |> dplyr::mutate(metodo = factor(metodo, levels = metodos))
  g <- ggplot(d, aes(log_razao, erro_I, colour = metodo, shape = metodo)) +
    geom_hline(yintercept = .05, colour = cores[["neutro"]], linewidth = .9) +
    geom_line(linewidth = 1.1) + geom_point(size = 3.2) +
    scale_colour_manual(values = cor[metodos], labels = rot[metodos], name = NULL) +
    scale_shape_manual(values = c(16, 17, 15, 18, 8)[seq_along(metodos)], labels = rot[metodos], name = NULL) +
    scale_y_continuous(limits = c(0, NA), labels = \(x) paste0(round(100 * x), "%")) +
    labs(x = expression("razão de taxas entre os clados, " * log(sigma[1]^2 / sigma[2]^2)), y = "erro tipo I") +
    tema_aula(15) + theme(legend.position = "right")
  # árvores: taxa homogênea e σ²₂ = 0,01 (ramos do clado 2 encolhidos)
  tr <- m$arvore; cor_r <- rep(cores[["neutro"]], nrow(tr$edge)); cor_r[m$desc2] <- cores[["ferrugem"]]
  tr2 <- tr; tr2$edge.length[m$desc2] <- tr2$edge.length[m$desc2] / 100
  a1 <- plot_arvore(tr, cor_ramo = cor_r, larg = .35, rotulos = FALSE) + labs(title = expression(sigma[1]^2 == sigma[2]^2)) +
    theme(plot.title = element_text(size = 14, hjust = .5, colour = cores[["texto"]]))
  a2 <- plot_arvore(tr2, cor_ramo = cor_r, larg = .35, rotulos = FALSE) + labs(title = expression(sigma[2]^2 == sigma[1]^2 / 100)) +
    theme(plot.title = element_text(size = 14, hjust = .5, colour = cores[["texto"]]))
  g + (a1 / a2) + plot_layout(widths = c(2.4, 1))
}

#' Evolução não replicada: X e Y independentes (BM) numa árvore de 64
#' espécies, mais um salto grande nos dois atributos num único ramo.
#' Compara a inclinação dos contrastes (= PGLS sob BM) por mínimos quadrados
#' e por um M-estimador redescendente (bisquare de Tukey; IRLS, pela origem).
robusta_sim <- function(n = 64, salto = 6, seed = 47) {
  set.seed(seed)
  tr <- phytools::pbtree(n = n, scale = 1)
  # ramo do salto: o mais longo entre os que levam a clados de 5 a 12 espécies
  nos <- (n + 2):(n + tr$Nnode); tam <- sapply(nos, \(k) length(ape::extract.clade(tr, k)$tip.label))
  comp <- tr$edge.length[match(nos, tr$edge[, 2])]
  ok <- tam >= 5 & tam <= 12; no <- nos[ok][which.max(comp[ok])]; pts <- ape::extract.clade(tr, no)$tip.label
  x <- phytools::fastBM(tr); y <- phytools::fastBM(tr)
  x[pts] <- x[pts] + salto; y[pts] <- y[pts] + salto
  cx <- ape::pic(x, tr); cy <- ape::pic(y, tr)
  ols <- lm(cy ~ cx - 1)
  # M-estimador redescendente (bisquare de Tukey) por IRLS, partindo da
  # mediana das razões cy/cx (robusta): pesa zero os contrastes muito fora
  bisquare <- function(k = 4.685, it = 100) {
    b <- median(cy / cx)
    for (i in seq_len(it)) { r <- cy - b * cx; u <- r / (k * mad(r)); w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
      b <- sum(w * cx * cy) / sum(w * cx^2) }
    list(b = unname(b), w = w)
  }
  h <- bisquare()
  list(arvore = tr, no = no, pontas = pts, cx = cx, cy = cy, b_ols = unname(coef(ols)),
       p_ols = summary(ols)$coefficients[1, 4], b_rob = h$b, w = h$w)
}
fig_robusta <- function(r = robusta_sim()) {
  tr <- r$arvore
  e_salto <- which(tr$edge[, 2] == r$no)
  cor_r <- rep(cores[["neutro"]], nrow(tr$edge)); cor_r[e_salto] <- cores[["ferrugem"]]
  larg <- rep(.4, nrow(tr$edge)); larg[e_salto] <- 2.2
  arv <- plot_arvore(tr, cor_ramo = cor_r, larg = larg, rotulos = FALSE) +
    labs(title = "salto num ramo") +
    theme(plot.title = element_text(size = 15, hjust = .5, colour = cores[["texto"]]))
  d <- tibble::tibble(cx = r$cx, cy = r$cy, fora = r$w == 0)
  retas <- tibble::tibble(b = c(r$b_ols, r$b_rob), m = factor(c("mínimos quadrados (= PGLS)", "robusta (bisquare)"),
                                                            levels = c("mínimos quadrados (= PGLS)", "robusta (bisquare)")))
  disp <- ggplot(d, aes(cx, cy)) +
    geom_hline(yintercept = 0, colour = cores[["neutro"]]) + geom_vline(xintercept = 0, colour = cores[["neutro"]]) +
    geom_abline(data = retas, aes(intercept = 0, slope = b, colour = m, linetype = m), linewidth = 1.3) +
    geom_point(aes(fill = fora), shape = 21, size = 3.4, colour = "white", stroke = .5) +
    scale_fill_manual(values = c(`FALSE` = cores[["accent"]], `TRUE` = cores[["ferrugem"]]),
                      labels = c("peso > 0", "peso zero"), name = NULL) +
    scale_colour_manual(values = c(cores[["ferrugem"]], cores[["texto"]]), name = NULL) +
    scale_linetype_manual(values = c("solid", "22"), name = NULL) +
    labs(x = "contrastes de X", y = "contrastes de Y") + tema_aula(15) + theme(legend.position = "right")
  arv + disp + plot_layout(widths = c(1, 2.1))
}

#' Incerteza filogenética: a inclinação do PGLS em 100 árvores com
#' comprimentos de ramo perturbados (ilustração)
incerteza <- function(n = 100, sd_log = .4, seed = 44) {
  m <- modelos_anolis(); d <- m$dados; tr <- m$arvore
  set.seed(seed)
  b <- replicate(n, {
    t2 <- tr; t2$edge.length <- tr$edge.length * exp(rnorm(length(tr$edge.length), 0, sd_log))
    C <- ape::vcv(t2)[d$sp, d$sp]; Ci <- solve(C); X <- cbind(1, d$svl)
    solve(t(X) %*% Ci %*% X, t(X) %*% Ci %*% d$hll)[2]
  })
  list(b = b, b_orig = unname(coef(m$bm)[2]))
}
fig_incerteza <- function(i = incerteza()) {
  ggplot(tibble(b = i$b), aes(b)) +
    geom_histogram(bins = 25, fill = cores[["accent"]], colour = cores[["papel"]]) +
    geom_vline(xintercept = i$b_orig, colour = cores[["ferrugem"]], linewidth = 1.3) +
    annotate("text", x = i$b_orig, y = Inf, vjust = 1.5, hjust = -.05, size = 5.5, colour = cores[["ferrugem"]],
             label = "árvore original") +
    labs(x = "inclinação de membro posterior × SVL (PGLS, BM)", y = "árvores") + tema_aula(16)
}
