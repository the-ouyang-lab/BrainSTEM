#' Function to download fetal midbrain atlas
#'
#' Function to download a seurat object containing the fetal midbrain atlas from the zenodo repository
#'
#' @param file path to save the file 
#' @param mini True to download a downsampled atlas which contains 10\% of the cells in the fetal midbrain atlas. Default is FALSE
#' @param timeout_s set time limit in second for the download request
#'
#' @return seurat object saved
#'
#' @author Lisheng Xu
#'
#' @import httr
#' @export



downloadMBref <- function(file, mini = FALSE, timeout_s = 360000) {
  url = ifelse(isTRUE(mini),
               "https://zenodo.org/api/records/17291276/files/fetalMidBrainAtlas.noRNA.mini.rds/content",
               "https://zenodo.org/api/records/17291276/files/fetalMidBrainAtlas.noRNA.rds/content")
  httr::GET(
    url = url,
    httr::write_disk(path = file, overwrite = TRUE),
    httr::progress(),
    timeout(timeout_s)
  )
}


