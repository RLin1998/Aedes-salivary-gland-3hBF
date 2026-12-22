#!/usr/bin/env Rscript
# Rscript --vanilla Build_Figure3.R [project] [output]
#   [--plot-only | --extract] [--refresh-go] [--network=PATH] [--prism=PATH]
# With no arguments, recompute from the archived quantitative inputs. For the
# optional TIFF and workbook input check, pass --extract. See MainFigure3/Supplementary/README.md.
options(warn=1)
script <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(script,mustWork=TRUE))
for (f in c("Figure3_Overlap.R","Figure3_Networks.R","Figure3D.R","Figure3_ABC.R","Figure3E_Correlation.R"))
  source(file.path(here,f),encoding="UTF-8")

find_python <- function(poppler,extract) {
  # Support virtual environments and distributions that bundle Poppler and Python.
  bundled <- file.path(dirname(dirname(dirname(dirname(dirname(poppler))))),
                       "python","python.exe")
  choices <- unique(c(Sys.getenv("FIGURE3_PYTHON"),Sys.which(c("python3","python","py")),bundled))
  modules <- if (extract) "import pypdf,openpyxl,PIL" else "import pypdf"
  for (p in choices[nzchar(choices)]) {
    if (!file.exists(p) || grepl("Microsoft/WindowsApps/python",chartr("\\","/",p),ignore.case=TRUE)) next
    status <- tryCatch(system2(p,c("-B","-c",shQuote(modules)),stdout=FALSE,stderr=FALSE),
                       error=function(e) 1L)
    if (status==0L) return(p)
  }
  stop("Set FIGURE3_PYTHON to a Python interpreter with pypdf",
       if(extract) ", openpyxl and Pillow" else "", ".")
}
run_checked <- function(program,args) {
  if (system2(program,vapply(args,shQuote,character(1),USE.NAMES=FALSE))!=0L)
    stop("Could not complete ",basename(program))
}
main <- function(args) {
  positional <- args[!startsWith(args,"--")]
  flags <- setdiff(args,positional)
  if (length(positional)>2 || any(!grepl("^--(plot-only|extract|refresh-go|network=.+|prism=.+)$",flags)))
    stop("See command line options in Build_Figure3.R.")
  option_path <- function(key) {
    prefix <- paste0("--",key,"=")
    val <- flags[startsWith(flags,prefix)]
    if (length(val)>1L) stop("Repeated option: ",key)
    if (length(val)) normalizePath(substring(val,nchar(prefix)+1L),mustWork=TRUE) else NULL
  }
  project <- normalizePath(if(length(positional)) positional[1] else here,mustWork=TRUE)
  original <- file.path(project,"MainFigure3")
  out <- if(length(positional)>1) positional[2] else original
  network <- option_path("network")
  prism <- option_path("prism")
  refresh_go <- "--refresh-go" %in% flags
  extract <- "--extract" %in% flags || !is.null(prism)
  only <- "--plot-only" %in% flags
  if (only && (extract || refresh_go || !is.null(network))) stop("Use --plot-only on its own.")
  poppler <- Sys.which("pdftoppm")
  if (!nzchar(poppler)) stop("Add pdftoppm (Poppler) to PATH.")
  py <- find_python(poppler,extract)
  if (!capabilities("cairo")) stop("Cairo graphics support is required.")
  supp <- file.path(out,"Supplementary")
  src <- file.path(supp,"Figure_3_source_data")
  dir.create(src,recursive=TRUE,showWarnings=FALSE)
  # Seed a separate reproduction directory. Exclude existing figure files.
  if (normalizePath(out)!=normalizePath(original)) {
    input <- file.path(original,"Supplementary")
    for (p in list.files(input,recursive=TRUE)) {
      if (!grepl("\\.(csv|txt|zip|png)$",p,ignore.case=TRUE) || grepl("^Figure_S3\\.png$",p)) next
      dest <- file.path(supp,p)
      if (!file.exists(dest)) {
        dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
        if (!file.copy(file.path(input,p),dest)) stop("Cannot copy input ",p)
      }
    }
  }
  stage <- tempfile("figure3-")
  dir.create(stage)
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  local_run <- function(name) sys.source(file.path(here,name),envir=new.env(parent=environment()))
  if (!only) {
    compute_abcd(project,out,network)
    if (extract) run_checked(py,c("-B",file.path(here,"Figure3_Inputs.py"),project,out,prism))
    local_run("Figure3E_S3_Statistics.R")
    local_run("FigureS3_GO.R")
  }
  panel_e <- read_figure3e(project,supp,src)
  write_figure3e_correlations(panel_e,src)
  draw_abcd(supp,src,stage)
  local_run("Figure3E_S3_Plot.R")
  run_checked(py,c("-B",file.path(here,"Figure3_Assemble.py"),stage))
  run_checked(poppler,c("-r","300","-png","-singlefile",file.path(stage,"Figure3_with_E.pdf"),
                        file.path(stage,"Figure3_with_E")))
  products <- c("Figure3_with_E.pdf","Figure3_with_E.png","Figure_S3.pdf","Figure_S3.png","ROI_review.pdf")
  target <- c(file.path(out,paste0(stem,c(".pdf",".png"))),file.path(supp,products[3:4]),
              file.path(src,products[5]))
  stopifnot(all(file.size(file.path(stage,products))>0))
  for(i in seq_along(products))
    if (!file.copy(file.path(stage,products[i]),target[i],overwrite=TRUE)) stop("Cannot save ",target[i])
  message("Updated Figure 3 and Figure S3 in ",normalizePath(out))
}
main(commandArgs(trailingOnly=TRUE))
