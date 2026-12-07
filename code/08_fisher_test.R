# Fisher's exact test: Group 1 vs other groups, outlets 01-02 vs other outlets


tab <- matrix(c(17, 0, 13, 70),
              nrow = 2, byrow = TRUE)

fisher.test(tab)
