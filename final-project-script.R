load("data/products/ORDER_OF_THE_FOREST_glwd_2026.RDATA")

train %>% nrow()
test %>% nrow()

all(colnames(train) == colnames(test))

test$pred_fch4 <- predict(fch4_rf, test)

ggplot(test, aes(x = FCH4_F_gC, y = pred_fch4)) +
  geom_point(alpha = 0.65) +
  geom_abline(slope = 1, intercept = 0, color = "red") +
  labs(title = "Observed vs. predicted methane flux",
       x = "Observed FCH4_F_gC",
       y = "Predicted FCH4_F_gC")


test <- test %>%
  mutate(residual = FCH4_F_gC - pred_fch4)

ggplot(test, aes(x = pred_fch4, y = residual)) +
  geom_point(alpha = 0.65) +
  geom_hline(yintercept = 0, color = "red") +
  labs(title = "Residuals vs. predicted methane flux",
       x = "Predicted FCH4_F_gC",
       y = "Residual")


ggplot(test, aes(x = residual)) +
  geom_histogram(color = "black", fill = "white") +
  labs(title = "Residual distribution",
       x = "Residual",
       y = "Count")


ggplot(test, aes(x = FCH4_F_gC, y = residual)) +
  geom_point(alpha = 0.65) +
  geom_hline(yintercept = 0, color = "red") +
  labs(title = "Residuals vs. observed methane flux",
       x = "Observed FCH4_F_gC",
       y = "Residual")

