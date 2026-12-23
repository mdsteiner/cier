# Run after every change to inst/REFERENCES.bib. R reads the .rds first; without it, everybody
# who installs from source would need the bibtex package.
saveRDS(unname(bibtex::read.bib("inst/REFERENCES.bib")), "inst/REFERENCES.rds", version = 3)
