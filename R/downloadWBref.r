#' Function to download fetal whole brain atlas
#'
#' Function to download a seurat object containing the fetal whole brain atlas from the zenodo repository
#'
#' @param file path to save the file 
#' @param mini True to download a downsampled atlas which contains 10\% of the cells in the fetal whole brain atlas. Default is FALSE
#' @param timeout_s set time limit in second for the download request
#'
#' @return seurat object saved
#'
#' @author Lisheng Xu
#'
#' @import httr
#' @export



downloadWBref <- function(file, mini = FALSE, timeout_s = 360000) {
  url = ifelse(isTRUE(mini),
               "https://zenodo.org/api/records/17291276/files/fetalWholeBrainAtlas.noRNA.mini.rds/content",
               "https://zenodo.org/api/records/17291276/files/fetalWholeBrainAtlas.noRNA.rds/content")
  httr::GET(
    url = url,
    httr::write_disk(path = file, overwrite = TRUE),
    httr::progress(),
    timeout(timeout_s)
  )
}


