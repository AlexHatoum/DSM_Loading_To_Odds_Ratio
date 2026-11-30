Lambda_To_Odds <- function(lambda, disorder_prev, symptom_ratio = 1.5) {
  # Validate inputs
  if (lambda <= -1 || lambda >= 1) {
    stop("'lambda' must be strictly between -1 and 1.")
  }
  if (disorder_prev <= 0 || disorder_prev >= 1) {
    stop("'disorder_prev' must be a proportion between 0 and 1 (e.g., 0.05 for 5%).")
  }
  
  symptom_prev <- disorder_prev * symptom_ratio
  if (symptom_prev <= 0 || symptom_prev >= 1) {
    stop("Implied symptom prevalence (disorder_prev * symptom_ratio) must be strictly between 0 and 1.")
  }
  
  # Convert tail prevalences to standard normal z-score thresholds
  tau_D <- qnorm(1 - disorder_prev)
  tau_S <- qnorm(1 - symptom_prev)
  
  # Evaluate bivariate normal CDF P(D = 0, S = 0) via exact 1D conditional integration
  # (Requires zero external packages)
  p00 <- integrate(
    f = function(x) dnorm(x) * pnorm((tau_S - lambda * x) / sqrt(1 - lambda^2)),
    lower = -Inf,
    upper = tau_D,
    rel.tol = 1e-10
  )$value
  
  # Solve remaining 2x2 joint probabilities from fixed marginals
  p01 <- (1 - disorder_prev) - p00  # No disorder, symptom present
  p10 <- (1 - symptom_prev) - p00   # Disorder present, no symptom
  p11 <- 1 - (p00 + p01 + p10)      # Both disorder and symptom present
  
  # Calculate Odds Ratio and conditional disorder probabilities
  odds_ratio <- (p11 * p00) / (p10 * p01)
  risk_present <- p11 / symptom_prev
  risk_absent  <- p10 / (1 - symptom_prev)
  
  # Return structured summary
  list(
    odds_ratio           = odds_ratio,
    risk_symptom_present = risk_present,
    risk_symptom_absent  = risk_absent,
    r_squared            = lambda^2,
    disorder_prev        = disorder_prev,
    symptom_prev         = symptom_prev,
    joint_probs          = matrix(
      c(p00, p01, p10, p11),
      nrow = 2,
      byrow = TRUE,
      dimnames = list(
        Disorder = c("Absent (0)", "Present (1)"),
        Symptom  = c("Absent (0)", "Present (1)")
      )
    )
  )
}
