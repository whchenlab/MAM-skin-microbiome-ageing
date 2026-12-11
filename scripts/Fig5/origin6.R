## Canonical taxon-origin scheme (6 classes) - single source of truth for figures.
## Agreed 2026-10-28; supersedes the 5-class hbn_species_origin5.tsv (Unresolved retired,
## Gut added). Regenerate the source table with:  python3 origin_final_classification.py
##
## source() this file from every origin-coloured figure script.

ORIGIN_TSV <- "hbn_species_final_classification.tsv"

OCLS  <- c("Host-related", "Oral", "Environmental", "Urogenital", "Gut", "Uncertain")

OCOL6 <- c("Host-related"  = "#1F7A8A",
           "Oral"          = "#E18727",
           "Environmental" = "#A8971A",
           "Urogenital"    = "#7B2D8B",
           "Gut"           = "#3B6FB6",
           "Uncertain"     = "grey62")

## the pathway (pwage) pipeline uses underscore keys and keeps two extra HUMAnN buckets
GKEY <- c("Host-related" = "Host_related", "Oral" = "Oral",
          "Environmental" = "Environmental", "Urogenital" = "Urogenital",
          "Gut" = "Gut", "Uncertain" = "Uncertain")

## species -> final class (names are MetaPhlAn species names WITHOUT the s__ prefix)
read_origin6 <- function(dir = ".", path = ORIGIN_TSV) {
  o <- read.delim(file.path(dir, path), colClasses = "character",
                  quote = "", comment.char = "")
  stopifnot(all(c("species", "final_class") %in% names(o)))
  setNames(o$final_class, o$species)
}
