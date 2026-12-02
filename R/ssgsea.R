# ssGSEA (single-sample Gene Set Enrichment Analysis) — 3주차 실습용 함수
#
# 사용법:  score <- ssgsea(expr, gene_sets)
#   expr      : 유전자 × 환자 행렬 (행 이름 = 유전자 기호), 예: log2(TPM + 1)
#   gene_sets : 이름 붙은 list, 각 원소 = 유전자 기호 벡터 (예: Hallmark 50개)
#   결과      : 환자 × gene set 점수 행렬
#
# 원리 (환자 한 명씩):
#   1) 그 환자의 유전자 2만 개를 발현 순으로 줄 세운다
#   2) gene set 유전자들이 줄의 위쪽(발현 높은 쪽)에 몰려 있으면 점수가 높고, 아래쪽에 몰려 있으면 낮다
#   3) 마지막에 전체 점수 범위로 나눠 크기를 맞춘다
# Barbie et al. Nature 2009의 ssGSEA 정의, GSVA 패키지 method = "ssgsea"(alpha = 0.25, 정규화 포함)와 같은 계산을
# 순위 합으로 간단히 쓴 것. 실제 연구에서는 GSVA 패키지를 주로 쓴다: gsva(ssgseaParam(expr, gene_sets))
ssgsea <- function(expr, gene_sets, alpha = 0.25) {
  expr <- as.matrix(expr)
  gene_sets <- lapply(gene_sets, intersect, rownames(expr))   # 데이터에 있는 유전자만
  N <- nrow(expr)
  es <- t(sapply(seq_len(ncol(expr)), function(j) {
    r <- rank(expr[, j], ties.method = "average")              # 발현 순위 (클수록 발현 높음)
    sapply(gene_sets, function(s) {
      h <- match(s, rownames(expr)); k <- length(h); w <- r[h]^alpha
      sum(r[h] * w) / sum(w) - (N * (N + 1) / 2 - sum(r[h])) / (N - k)
    })
  }))
  dimnames(es) <- list(colnames(expr), names(gene_sets))
  es / diff(range(es))
}
