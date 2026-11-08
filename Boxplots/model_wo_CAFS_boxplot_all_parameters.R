set.seed(43)

#Change the path 
#Choose the data file so that the word file 
#and the R code are in the same folder
setwd(dirname(file.choose()))

#Install & call
#install.packages("docxtractr")
library(docxtractr)
#library(officer)


#############################################################
#############################################################
###################### Parameters without CAFs ##############
#############################################################
# Read the Word file using docxtractr
doc <- docxtractr::read_docx("mode_parameters_wo_CAF.docx")

# Extract the table
df <- docxtractr::docx_extract_tbl(doc)

#Rename the columns
colnames(df) <- c("E2", 
                  "k1_hat","alpha1","beta_c","db","ER0","E2ER0","c")

#Specify the type of data in each column
numeric_cols <- c("k1_hat","alpha1","beta_c","db","ER0","E2ER0","c")
df[numeric_cols] <- lapply(df[numeric_cols], as.numeric)

#Categorize wrt E2 level
df$E2 <- rep(c("L", "M", "H"), each = 5)

#Mean of the numeric values
colMeans(df[sapply(df, is.numeric)], na.rm = TRUE)

#Print
head(df)

# Plot
library(tidyr)

df_long <- pivot_longer(
  df,
  cols = -E2,
  names_to = "parameter",
  values_to = "value"
)

library(ggplot2)

ggplot(df_long, aes(x = E2, y = value, fill = E2)) +
  geom_boxplot() +
  facet_wrap(~ parameter, scales = "free_y") +
  labs(title = "Conditional mode results per individual (without CAFs)",
       x = "E2",
       y = "Value") +
  theme_bw()
 

#############################################################
# Read the Word file using docxtractr
doc3 <- docxtractr::read_docx("mean_parameters_wo_CAF.docx")

# Extract the table
df3 <- docxtractr::docx_extract_tbl(doc3)

#Rename the columns
colnames(df3) <- c("E2", 
                   "k1_hat","alpha1","beta_c","db","ER0","E2ER0","c")

#Specify the type of data in each column
numeric_cols <- c("k1_hat","alpha1","beta_c","db","ER0","E2ER0","c")
df3[numeric_cols] <- lapply(df3[numeric_cols], as.numeric)

#Categorize wrt E2 level
df3$E2 <- rep(c("L", "M", "H"), each = 5)

#Print
head(df3)

# Plot
library(tidyr)

df3_long <- pivot_longer(
  df3,
  cols = -E2,
  names_to = "parameter",
  values_to = "value"
)

library(ggplot2)

ggplot(df3_long, aes(x = E2, y = value, fill = E2)) +
  geom_boxplot() +
  facet_wrap(~ parameter, scales = "free_y") +
  labs(title = "Conditional mean results per individual (without CAFs)",
       x = "E2",
       y = "Value") +
  theme_bw()

#############################################################
#############################################################
###################### Parameters with CAFs #################
#############################################################
# Read the Word file using docxtractr
doc2 <- docxtractr::read_docx("mean_parameters_with_CAF.docx")

# Extract the table
df2 <- docxtractr::docx_extract_tbl(doc2)

colnames(df2) <- c("E2", 
                  "k2", "alpha2", "d3", "alpha3")

numeric_cols <- c("k2", "alpha2", "d3", "alpha3")
df2[numeric_cols] <- lapply(df2[numeric_cols], as.numeric)

#Categorize wrt E2 level
df2$E2 <- rep(c("L", "M", "H"), each = 5)

#Mean of the numeric values
colMeans(df2[sapply(df2, is.numeric)], na.rm = TRUE)

library(tidyr)

  df2 <- pivot_longer(
  df2,
  cols = -E2,
  names_to = "parameter",
  values_to = "value"
)

library(ggplot2)

ggplot(df2, aes(x = E2, y = value, fill = E2)) +
  geom_boxplot() +
  facet_wrap(~ parameter, scales = "free_y") +
  labs(title = "Conditional mean results per individual (with CAFs)",
       x = "E2",
       y = "Value") +
  theme_bw()

###############################################################
# Read the Word file using docxtractr
doc4 <- docxtractr::read_docx("mode_parameters_with_CAF.docx")

# Extract the table
df4 <- docxtractr::docx_extract_tbl(doc4)

colnames(df4) <- c("E2", 
                   "k2", "alpha2", "d3", "alpha3")

numeric_cols <- c("k2", "alpha2", "d3", "alpha3")
df4[numeric_cols] <- lapply(df4[numeric_cols], as.numeric)

#Mean of the numeric values
colMeans(df4[sapply(df4, is.numeric)], na.rm = TRUE)


#Categorize wrt E2 level
df4$E2 <- rep(c("L", "M", "H"), each = 5)

library(tidyr)

df4 <- pivot_longer(
  df4,
  cols = -E2,
  names_to = "parameter",
  values_to = "value"
)

library(ggplot2)

ggplot(df4, aes(x = E2, y = value, fill = E2)) +
  geom_boxplot() +
  facet_wrap(~ parameter, scales = "free_y") +
  labs(title = "Conditional mode results per individual (with CAFs)",
       x = "E2",
       y = "Value") +
  theme_bw()
