#' Line graph showing the results of \code{\link{vikor}} across different
#' decision-making strategy values of variable v.  
#'
#' @description
#' This function produces a line graph that visualizes the results of
#' \code{\link{vikor}} the Q-values obtained across different decision-making 
#' strategy values of variable v.
#' 
#' @param x An object of class \code{\link{vikor}}.
#' @param v A numeric vector of v values to be used for the sensitivity
#'   analysis. Should be between 0 and 1. If not specified, it set values ranging from
#'   0 to 1 with a step equal to 0.1.
#' @param v.ref A numeric value of variable v to be used as the reference for sorting
#'   treatments in the final graph. If NULL, then it is set equal to 0.5.
#' @param k A numeric value indicating the number of treatments to be plotted.
#'   By default, all available treatments are shown. In presence of many treatments, 
#'   it is advisable to limit the number of treatments to improve visibility.
#'   If specified, the first \code{k} treatments based on the hierarchy at
#'   \code{v.ref} will be plotted.
#' @param linewidth A numeric value specifying the width of the lines
#'   (default: 1.1).        
#' @param point.size A numeric value specifying the size of the points
#'   (default: 2).
#' @param \dots Additional arguments passed to \code{\link[mvnma]{vikor}}.
#'
#' @details
#' This function creates a line graph to visualize the Q-values
#' obtained from \code{\link{vikor}} across different values of variable v.
#' The order of treatments in the graph is based on their hierarchy at the
#' reference v value (\code{v.ref}). If not specified, this is set equal to 0.5
#' 
#' @return
#' A \code{ggplot} object.
#' 
#' @references
#' Evrenoglou T, Chaimani A, Ruecker G, Schwarzer G  (2026):
#' Identifying compromise solutions across multiple treatment benefit-harm profiles 
#' in multivariate network meta-analysis,
#' \url{https://arxiv.org/abs/2610.04711}
#'
#' @examples
#' # Locate file "mvnma_examples.rda" with mvnma() results
#' .fname <- system.file("extdata/mvnma_examples.rda", package = "mvnma")
#' load(.fname)
#' 
#' # Print the results of a bivariate network meta-analysis
#' mvnma12
#' 
#' # Rank treatments using SUCRAs
#' ranks12 <- mvrank(mvnma12, method = "sucra",
#'   small.values = c("undes", "undes"))
#' ranks12
#' 
#' # Get the best compromise solution across the efficacy outcomes
#' v1 <- vikor(ranks12)
#' # Visualize the results across the all possible v values
#' Q.plot(v1)
#'  
#' @export
#' 
Q.plot <- function(x,v = NULL,weights= NULL,k = NULL,v.ref = NULL,linewidth =1.1,point.size = 2,...){

chkclass(x, "vikor")
#
chknumeric(v)
chknumeric(v.ref, min = 0, max = 1)
chknumeric(k, min = 0)
#
if(is.null(weights)) weights <- attr(x,"weights")

method <- attributes(x)$ranking.method

if(is.null(v)) v <- seq(0,1,by = 0.10)

if(is.null(v.ref)) v.ref <- 0.5

v1 <- Q <- vector("list")

performance.table <- attributes(x)$performance.table

for(i in 1:length(v)){

if(method != "ranks"){  
v1[[i]] <- vikor_internal(performance.table,weights=weights,v = v[i])
} else{
  v1[[i]] <- fuzzy_vikor_internal(performance.table,weights=weights,v = v[i]) 
  }

Q[[i]] <- v1[[i]]$Q

names(Q[[i]]) <- row.names(v1[[i]])

Q[[i]] <- data.frame("treat"= names(Q[[i]]),"Q" = Q[[i]],"v" = v[i])

row.names(Q[[i]]) <- NULL

}

Q.res <- bind_rows(Q)

if(!is.null(k)){
  
  if(method != "ranks"){  
    vikor.ref <- vikor_internal(performance.table,weights=weights,v = v.ref)  
  } else{
    vikor.ref <- fuzzy_vikor_internal(performance.table,weights=weights,v = v.ref) 
  }  
  
trts <- row.names(vikor.ref)[1:k]

Q.res <- Q.res %>% 
  filter(treat %in% trts)

Q.res$treat <- factor(Q.res$treat,levels = trts)

}

graph <- ggplot(Q.res, aes(x = v, y = Q, color = treat)) +
  geom_line(linewidth = linewidth) +
  geom_point(size = point.size) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_minimal() +
  xlab("v") +
  ylab("Q-value") +
  scale_x_continuous(breaks = v) +
  guides(color = guide_legend(title = "Treatment"))

attr(graph,"data") <- Q.res

graph

}

