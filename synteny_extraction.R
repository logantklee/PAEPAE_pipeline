#!/usr/bin/env Rscript

# Select desired quality checks for species to be filtered on 
    # exonscaffolds_check: MANDATORY, sequences cannot be reconstructed if false
    # strandedness_check: Checks if gene is on the same strand as in the human genome, not recommended
    # strandpattern_check: Checks if gene is on the same strand relative to synteny gene as in the human genome
    # internalscaffolds_check: Checks if all exons are found on the same scaffold
    # syntenyscaffolds_check: Checks if exons are on the same scaffold as their synteny gene
    # syntenydistance_check: Checks if exons and synteny genes are a reasonable distance apart
    # bestscore_check: Checks if the scaffold selected was that with the best

filterby_checks <- c("exonscaffolds_check", "syntenyscaffolds_check")

suppressWarnings(
  suppressPackageStartupMessages({
    library(ape)
    library(dplyr)
    library(tidyr)
    library(stringr)
    library(tibble)
    library(seqinr)
    library(Biostrings)
  }))

# extracts command line arguments
# order: infocsv_path, genome_path, output_path, species
args <- commandArgs(trailingOnly = TRUE)

# extracts info from trailing arguments
if (length(args) == 5) {
  infocsv_path <- args[1]
  genome_path <- args[2]
  output_path <- args[3]
  species <- args[4]
  numHits <- as.numeric(args[5])
} else {
  stop("Error: Expected 5 arguments
       info.csv path, genome path, test results path, species name, number of exonerate hits to be considered")
}

# Identifies various exon files for analysis
suppressWarnings(
  info_csv <- read.csv(infocsv_path)
)
borderingexons_files <- c(info_csv$borders_on[!(info_csv$gene_of_interest)])

if(length(borderingexons_files) == 0 || borderingexons_files[1] == "") {
  borderingexons_files <- NULL
}
innerexons_files <- str_split_1(info_csv$borders_on[info_csv$gene_of_interest], "; ")
if(length(innerexons_files) == 0 || innerexons_files[1] == ""){
  innerexons_files <- NULL
}
exons_files <- c(borderingexons_files, innerexons_files)

# reads genome into code
genome <- readDNAStringSet(file = genome_path)
names(genome) <- sub(" .*", "", names(genome))

# initializes vectors for later in code
BestScaffold <- character()
strandednessCheck <- logical()
strandpatternCheck <- logical()
exonscaffoldCheck <- logical()
syntenyscaffoldCheck <- logical()
syntenydistanceCheck <- logical()
bestqualityscoreCheck <- logical()

# cycles through each exon bordering a neighbor gene
for(j in 1:length(exons_files)){
  strandBestSyntenySequence <- NA
  exonGeneofInterest.fa <- exons_files[j]
  exonGeneofInterest <- sub("\\..*", "", exonGeneofInterest.fa)
  if(exonGeneofInterest.fa %in% borderingexons_files){
    borderingexon <- TRUE
  } else {
    borderingexon <- FALSE
  }
  
  # creates a dataframe containing the genes and their information
  genes <- info_csv |>
    filter(gene_of_interest | borders_on == exonGeneofInterest.fa)
  if(borderingexon){
    synteny_fasta <- genes$file_name[!(genes$gene_of_interest)]
  }
  GeneofInterest <- genes$gene_name[genes$gene_of_interest]
  SyntenyGene <- genes$gene_name[!genes$gene_of_interest]
  # checks if distance metric is to be used
  distanceChecking <- FALSE
  if(borderingexon && "distance" %in% colnames(genes)){
    distanceChecking <- TRUE
    if(genes$distance[!genes$gene_of_interest] < 1000){
      SyntenyDistance <- genes$distance[!genes$gene_of_interest] + 1000
    } else {
      SyntenyDistance <- genes$distance[!genes$gene_of_interest] * 1.2
    }
  }
  
  # finds output file path and name
  output_folder <- file.path(output_path, species)
  fasta_parts <- list.files(output_folder)
  fasta_parts <- fasta_parts[(startsWith(fasta_parts, paste0(species, ".part")) &
                                            endsWith(fasta_parts, paste0(".", exonGeneofInterest.fa, ".exonerate.out")))]
  fasta_parts_numbers <- as.integer(str_extract(fasta_parts, "(?<=part)\\d+"))
  fasta_parts <- fasta_parts[order(fasta_parts_numbers)]
  if(length(fasta_parts) == 0){ 
    stop(paste0("No exonerate output files found for ", exonGeneofInterest.fa, " in ", output_folder, "."))
  }
  
  # downloads synteny gene .gff file
  if(borderingexon){
    suppressWarnings({
      filename <- file.path(output_path, species, 
                            paste0(species, ".", genes$file_name[genes$gene_of_interest == FALSE], ".exonerate.out"))
      varname <- paste0(species, 
                        genes$gene_name[genes$gene_of_interest==FALSE])
      file <- read.gff(filename)
      assign(varname, file)
    })
  }
  
  for(h in 1:length(fasta_parts)){
    # downloads all exon piece .gff files
    suppressWarnings({
      filename <- file.path(output_path, species, fasta_parts[h])
      varname <- paste0(exonGeneofInterest, "part", h)
      file <- read.gff(filename)
      assign(varname, file)
    })
  }
  
  # creates empty dataframe for best hits of each gene
  besthits <- tibble(seqid = factor(),
                     strand = logical(),
                     score = double(),
                     gene = character(),
                     start = integer(),
                     end = integer())
  
  # takes best hits for parts of exon, combines into one data frame
  for(h in 1:length(fasta_parts)){
    varname <- paste0("best", exonGeneofInterest, "part", h)
    file <- get(paste0(exonGeneofInterest, "part", h)) |>
      filter(type == "gene") |>
      filter(!is.na(seqid), !is.na(score),
         !is.na(strand), !is.na(start), !is.na(end)) |>
      slice_max(score, n = 2*numHits, with_ties = FALSE) |>
      select(seqid, strand, score, start, end) |>
      mutate(gene = GeneofInterest, part = h)
    file$strand <- (file$strand == "+")
    besthits <- bind_rows(besthits, file)
  }
  
  # takes the best hits for synteny gene
  if(borderingexon){
    varname <- paste0("best", species, genes$gene_name[!genes$gene_of_interest]) 
    file <- get(paste0(species, genes$gene_name[!genes$gene_of_interest])) |>
      filter(type == "gene") |>
      filter(!is.na(seqid), !is.na(score),
         !is.na(strand), !is.na(start), !is.na(end)) |>
      slice_max(score, n = 2*numHits, with_ties = FALSE) |>
      select(seqid, strand, score, start, end) |>
      mutate(gene = genes$gene_name[!genes$gene_of_interest])
    # replaces "+" in strand with "TRUE"
    file$strand <- (file$strand == "+")
    besthits <- bind_rows(besthits, file)
  }
  
  # clean up seqid column, remove duplicates
  besthits$seqid <- str_replace(besthits$seqid, "^.*?(ENA)", "\\1")
  besthits <- distinct(besthits, seqid, strand, score, gene, start, end, part, .keep_all = TRUE)
  
  # if there are more than one sequences from the same scaffold, selects the better one
  besthits <- besthits |>
    group_by(seqid, gene, part) |>
    slice_max(score, n = 1, with_ties = FALSE) |>
    ungroup()
  
  # check for presence of shared scaffolds 
  strandCheck <- besthits |>
    pivot_wider(names_from = seqid, values_from = strand)
  strandCheck <- strandCheck |>
    select(score, gene, part,
           where(~ is.logical(.) &&
                   any(!is.na(.x[strandCheck$gene == GeneofInterest])))) |>
    filter(if_any(where(is.logical), ~ !is.na(.x)))
  
  # synteny scaffold check based on if any synteny scaffolds are shared with exon scaffolds
  if(borderingexon){
    syntenyscaffoldCheck[j] <- TRUE
    if(sum(strandCheck$gene == genes$gene_name[!genes$gene_of_interest]) == 0){
      syntenyscaffoldCheck[j] <- FALSE
    }
  } else {
    syntenyscaffoldCheck[j] <- NA
  }
  
  # checks if all parts of exon are on same scaffold
  # creates a dataframe containing only scaffolds with matches on every part of the exon
  samescaffoldCheck <- strandCheck |>
        select(score, where(~ is.logical(.) &&
                 n_distinct(strandCheck$part[!is.na(.) & strandCheck$gene == GeneofInterest]) 
                 == length(fasta_parts)))
  # follows through if all parts of exon are on the same scaffold
  if(ncol(samescaffoldCheck) > 1){
    # selects scaffolds in strandCheck only that have all parts present
    strandCheck <- strandCheck |>
      select(score, gene, part, colnames(samescaffoldCheck)) |>
      filter(if_any(where(is.logical), ~ !is.na(.)))
    BestScaffold[j] <- ""
    exonscaffoldCheck[j] <- TRUE
  } else {
    # if there is no scaffold shared across all parts of the exon, the "Best Scaffold" for this exon is indeterminable
    BestScaffold[j] <- NA
    exonscaffoldCheck[j] <- FALSE
  }
  
  if(borderingexon && syntenyscaffoldCheck[j]){
    # if exon cannot be found, synteny cannot be found either
    if(!isTRUE(exonscaffoldCheck[j])){
        syntenyscaffoldCheck[j] <- FALSE
    }
  
    # creates new rows for if strand/strandedness is correct or pattern matching
    if(syntenyscaffoldCheck[j]){
        strandCheck <- strandCheck |>
          rbind(as.list(rep(FALSE, ncol(strandCheck)))) |>
          rbind(as.list(rep(FALSE, ncol(strandCheck)))) |> 
          mutate(across(1:3, as.character))
        strandCheck[nrow(strandCheck)-1,1:3] <- list("strandednessCorrect", "strandednessCorrect", "strandednessCorrect")
        strandCheck[(nrow(strandCheck)),1:3] <- list("strandednessPattern", "strandednessPattern", "strandednessPattern")
    }
    
    # utilizes algorithm if there are one or more shared scaffolds
    if(syntenyscaffoldCheck[j] && ncol(strandCheck) > 3){
      # sets values in strandedness rows based on strandedness of matches in scaffolds
      for(i in 1:(ncol(strandCheck)-3)){
        # extracts name of scaffold being checked
        scaffoldName <- colnames(strandCheck)[3+i]
        # creates dataframe for scaffold being checked
        scaffoldCheck <- strandCheck |>
          select(score, gene, all_of(scaffoldName)) |>
          na.omit() |>
          slice_head(n = -2)
        # extracts genes table for only genes found in scaffoldCheck
        scaffoldGenes <- genes[genes$gene_name %in% scaffoldCheck$gene,]
        # arranges rows in scaffoldCheck to match those in scaffoldGenes
        scaffoldCheck <- scaffoldCheck[order(match(scaffoldCheck$gene, genes$gene_name)), ] |>
          distinct(gene, .data[[scaffoldName]])
        # checks if strandedness of gene is correct
        if(nrow(scaffoldCheck |> filter(gene == GeneofInterest)) > 1){
          scaffoldCheck <- scaffoldCheck |>
            filter(!(gene == GeneofInterest) |
                     get(scaffoldName) == scaffoldGenes$sense[scaffoldGenes$gene_of_interest])
        }
        geneStrandEDNESS <- scaffoldCheck |>
           filter(gene == GeneofInterest) |>
           pull(all_of(scaffoldName))
        if(length(geneStrandEDNESS) == 1 && geneStrandEDNESS == genes$sense[genes$gene_of_interest]){
          strandCheck[nrow(strandCheck)-1, 3+i] <- TRUE
        }
        # checks if pattern of gene strandedness is correct
        if(sum(scaffoldCheck |> 
               select(all_of(scaffoldName)) == 
               scaffoldGenes$sense) == 
           length(scaffoldGenes$sense) ||
           sum(scaffoldCheck |> 
               select(all_of(scaffoldName)) == 
               scaffoldGenes$sense) == 0){
          strandCheck[nrow(strandCheck), 3+i] <- TRUE
        }
      }
    }
  }
  
  if(!is.na(BestScaffold[j])){
      if(ncol(strandCheck) == 4){
        # takes only shared scaffold if there is only one shared scaffold
        BestScaffold[j]<- colnames(strandCheck)[4]
      } else {
        if(borderingexon){
          # removes scaffold from options if it matches neither strandedness nor pattern
          if(syntenyscaffoldCheck[j]){
            strandCheckScaffolds <- strandCheck |>
              select(4:last_col()) |> 
              select(where(~ sum(tail(.x, 2)) > 0)) |>
              slice_head(n = -2)
            strandCheckFirst3 <- strandCheck[, 1:3] |>
              slice_head(n = -2)
            if(ncol(strandCheckScaffolds) == 0){
              strandCheckScaffolds <- strandCheck |>
                select(4:last_col()) |>
                slice_head(n = -2)
            }
          } else {
            strandCheckScaffolds <- strandCheck |>
              select(4:last_col())
            strandCheckFirst3 <- strandCheck[, 1:3]
            if(ncol(strandCheckScaffolds) == 0){
              strandCheckScaffolds <- strandCheck |>
                select(4:last_col())
            }
          }
        } else {
          strandCheckFirst3 <- strandCheck[, 1:3]
          strandCheckScaffolds <- strandCheck |>
            select(4:last_col())
        }
        # selects scaffold with highest quality score sum
        strandCheckScaffolds_names <- colnames(strandCheckScaffolds)
        strandCheckScaffolds_scores <- c()
        for(i in 1:length(strandCheckScaffolds_names)){
          strandCheckScaffolds_scores[i] <- cbind(score=as.numeric(strandCheckFirst3$score), strandCheckScaffolds[, i]) |>
            filter(!is.na(.data[[strandCheckScaffolds_names[i]]]))  |>
            pull(score) |>
            sum()
        }
        # identifies name of best scaffold
        BestScaffold[j] <- strandCheckScaffolds_names[which.max(strandCheckScaffolds_scores)]
      }
  }
  
  # extracts information about best scaffold
  infoBestScaffold <- besthits |>
    filter(seqid == BestScaffold[j], gene == GeneofInterest) |>
    arrange(start)
  
  # determines strand of best sequence
  strandBestSequence <- NA
  if(!is.na(exonscaffoldCheck[j]) && exonscaffoldCheck[j]){
    if(sum(infoBestScaffold$strand) == nrow(infoBestScaffold)){
      strandBestSequence <- "+"
    } else if (sum(infoBestScaffold$strand) == 0){
      strandBestSequence <- "-"
    } else {
      exonscaffoldCheck[j] <- FALSE
    }
  } else {
    exonscaffoldCheck[j] <- FALSE
  }
  if(borderingexon && !isTRUE(exonscaffoldCheck[j])){
    syntenyscaffoldCheck[j] <- FALSE
  }
  
  # strandedness check for non-bordering exons
  if(!is.na(BestScaffold[j])){
      strandCheckStrandedness <- strandCheck |>
        filter(gene == GeneofInterest) |>
        pull(BestScaffold[j]) 
      strandCheckStrandedness <- strandCheckStrandedness[!is.na(strandCheckStrandedness)]
      if(((sum(strandCheckStrandedness) == length(strandCheckStrandedness)) &&
          genes$sense[genes$gene_of_interest]) ||
         (sum(strandCheckStrandedness) == 0) &&
         !genes$sense[genes$gene_of_interest]){
        strandednessCheck[j] <- TRUE
      } else if(((sum(strandCheckStrandedness) == length(strandCheckStrandedness)) &&
                 !genes$sense[genes$gene_of_interest]) ||
                (sum(strandCheckStrandedness) == 0) &&
                genes$sense[genes$gene_of_interest]){
        strandednessCheck[j] <- FALSE
      } else {
        strandednessCheck[j] <- NA
        exonscaffoldCheck[j] <- FALSE
      }
  }
  
  if(exonscaffoldCheck[j]){
    # strandedness check
    startBestSequence <- infoBestScaffold |>
      select(start, end) |>
      min()
    endBestSequence <- infoBestScaffold |>
      select(start, end) |>
      max()
    BestSequence <- subseq(
      genome[[BestScaffold[j]]],
      start = startBestSequence,
      end = endBestSequence)
    # reverse complement if necessary, transcription to RNA
    if(strandBestSequence == "-"){
      BestSequence <- reverseComplement(BestSequence)
    }
    BestSequence <- RNAStringSet(BestSequence)
    # returns best scaffold and best synteny scaffold
    names(BestSequence) <- species
    output_file <- file.path(output_folder, 
                             paste0(species, ".", exonGeneofInterest.fa))
    writeXStringSet(BestSequence, 
                    filepath = output_file, format = "fasta")
    # finds best synteny sequence and related info
  }
  
  # if best scaffold does not contain synteny scaffold, turns syntenyscaffoldCheck to false
  if(!is.na(BestScaffold[j]) && borderingexon && syntenyscaffoldCheck[j]){
    if(!(BestScaffold[j] %in% (besthits |> 
         filter(!(gene == GeneofInterest)) |>
         pull(seqid)))){
      syntenyscaffoldCheck[j] <- FALSE
    }
  }

  # finds best synteny scaffold
  if(borderingexon){
    if(syntenyscaffoldCheck[j]){
      infoBestSyntenyScaffold <- besthits |>
        filter(seqid == BestScaffold[j], !(gene == GeneofInterest))
      if(nrow(infoBestSyntenyScaffold) > 1){
        infoBestSyntenyScaffold <- infoBestSyntenyScaffold |>
          slice_max(score, n=1, with_ties=FALSE)
      }
      if(nrow(infoBestSyntenyScaffold) == 0){
        infoBestSyntenyScaffold <- besthits |>
          filter(!(gene == GeneofInterest)) |>
          slice_max(score, n=1, with_ties=FALSE)
      }
    } else {
      # if there is no shared scaffold, takes synteny sequence with highest score
      infoBestSyntenyScaffold <- besthits |>
        filter(!(gene == GeneofInterest)) |>
        slice_max(score, n=1, with_ties=FALSE)
      if(nrow(infoBestSyntenyScaffold) > 1){
        infoBestSyntenyScaffold <- infoBestSyntenyScaffold |>
          filter(infoBestSyntenyScaffold$strand == genes$sense[!genes$gene_of_interest])
      }
      if(nrow(infoBestSyntenyScaffold) > 1){
        infoBestSyntenyScaffold <- besthits |>
          filter(!(gene == GeneofInterest)) |>
          slice_max(score, n=1, with_ties=FALSE)
        infoBestSyntenyScaffold <- infoBestSyntenyScaffold[1,]
      }
    }
    if(nrow(infoBestSyntenyScaffold) == 0){
        syntenyscaffoldCheck[j] <- FALSE
        syntenydistanceCheck[j] <- FALSE
    } else {
        BestSyntenyScaffold = infoBestSyntenyScaffold$seqid
        beginningBestSyntenySequence <- infoBestSyntenyScaffold$start
        endBestSyntenySequence <- infoBestSyntenyScaffold$end
        if(infoBestSyntenyScaffold$strand){
          strandBestSyntenySequence <- "+" 
        } else {
          strandBestSyntenySequence <- "-" 
        }
        BestSyntenySequence <- subseq(
          genome[[BestSyntenyScaffold]],
          start = beginningBestSyntenySequence,
          end = endBestSyntenySequence)
        
        # re-checks synteny scaffold check
        if(borderingexon && syntenyscaffoldCheck[j]){
          syntenyscaffoldCheck[j] <- BestSyntenyScaffold == BestScaffold[j]
        }
        
        # performs synteny distance check
        if(distanceChecking){
          if(borderingexon && syntenyscaffoldCheck[j]){
          
            geneMin <- min(infoBestScaffold$start)
            geneMax <- max(infoBestScaffold$end)
            syntenyMin <- infoBestSyntenyScaffold$start[1]
            syntenyMax <- infoBestSyntenyScaffold$end[1]
            
            minSyntenyDistance <- max(0, max(geneMin, syntenyMin) - min(geneMax, syntenyMax))
            syntenydistanceCheck[j] <- minSyntenyDistance <= SyntenyDistance
          } else {
            syntenydistanceCheck[j] <- FALSE
          }
        }
        
        # reverse complement if necessary, transcription to RNA
        if(strandBestSyntenySequence == "-"){
          BestSyntenySequence <- reverseComplement(BestSyntenySequence)
        }
        
        # returns best synteny scaffold
        BestSyntenySequence <- RNAStringSet(BestSyntenySequence)
        names(BestSyntenySequence) <- species
        output_syntenyfile <- file.path(output_folder, 
                                        paste0(species, ".", synteny_fasta))
        writeXStringSet(BestSyntenySequence, 
                        filepath = output_syntenyfile, format = "fasta")
    }
  }
  
  # print summary info
  if(exonscaffoldCheck[j]){
    print(paste("Scaffold:", BestScaffold[j]))
    print(paste("      Start:", startBestSequence))
    print(paste("      End:", endBestSequence))
    print(paste("      Strand:", strandBestSequence))
  }
  
  # if not all exons are on the same scaffold, lists all scaffolds
  bestscoreexons <- besthits |>
    slice_max(score, by = part) |>
    filter(!is.na(part))
  if(!exonscaffoldCheck[j]){
    print(paste0("Error: Not all pieces of ", exonGeneofInterest.fa, " were found to be on the same strand"))
    if(!is.na(BestScaffold[j])){
      print(paste0("Best possible scaffold found was: ", BestScaffold))
    }
    for(i in seq_along(bestscoreexons$part)){
      print(paste("Part", bestscoreexons$part[i], "Scaffold:", bestscoreexons$seqid[i]))
      print(paste("      Start:", bestscoreexons$start[i]))
      print(paste("      End:", bestscoreexons$end[i]))
      print(paste("      Strand:", bestscoreexons$strand[i]))
    }
  }
  
  # scaffold quality checks:
  if(borderingexon){
    if(syntenyscaffoldCheck[j]){
      print(paste0("   # Quality checks for ", 
                   exonGeneofInterest, " and ", SyntenyGene, " #"))
    }
  } else {
    print(paste0("   # Quality checks for ", 
                 exonGeneofInterest))
  }
  # strandedness check
  if(borderingexon && syntenyscaffoldCheck[j]){
    strandednessCheck[j] <- strandCheck[nrow(strandCheck)-1, BestScaffold[j]][[1]]
  } else if(is.na(strandednessCheck[j]) || !strandednessCheck[j]){
    strandednessCheck[j] <- FALSE
  } else {
    strandednessCheck[j] <- (strandBestSequence == "+") == genes$sense[genes$gene_of_interest]
  }
  if(borderingexon && syntenyscaffoldCheck[j]){
    print(paste0("      QC strandedness check for ", 
                 exonGeneofInterest, " and ", SyntenyGene, 
                 ": ", strandednessCheck[j]))
  } else {
    print(paste0("      QC strandedness check for ", 
                 exonGeneofInterest, ": ", strandednessCheck[j]))
  }
  # strand pattern check
  if(borderingexon){
    if(syntenyscaffoldCheck[j]){
      strandpatternCheck[j] <- strandCheck[nrow(strandCheck), BestScaffold[j]][[1]]
    } else if (is.na(strandBestSequence) || is.na(strandBestSyntenySequence)) {
      strandpatternCheck[j] <- FALSE
    } else {
      strandpatternCheck[j] <- ((((strandBestSequence == "+") == genes$sense[genes$gene_of_interest] &&
                                    (strandBestSyntenySequence == "+") == genes$sense[!(genes$gene_of_interest)])) ||
                                  (!((strandBestSequence == "+") == genes$sense[genes$gene_of_interest]) &&
                                     !((strandBestSyntenySequence == "+") == genes$sense[!(genes$gene_of_interest)])))
    }
    print(paste0("      QC strand pattern check for ", 
                 exonGeneofInterest, " and ", SyntenyGene, 
                 ": ", strandpatternCheck[j]))
    if(exists("strandBestSequence")){
      print(paste0("         Actual pattern: ", 
                   exonGeneofInterest, " (", strandBestSequence, ") ", 
                   SyntenyGene, " (", strandBestSyntenySequence, ") "))
    }
  }
  # exon scaffold check
  if(borderingexon && syntenyscaffoldCheck[j]){
    print(paste0("      QC exon scaffold check for ", 
                 exonGeneofInterest, " and ", SyntenyGene, 
                 ": ", exonscaffoldCheck[j]))
  } else {
    print(paste0("      QC exon scaffold check for ", 
                 exonGeneofInterest, ": ", exonscaffoldCheck[j]))
  }
  # synteny scaffold check
  if(borderingexon && syntenyscaffoldCheck[j]){
    print(paste0("      QC synteny scaffold check for ", 
                 exonGeneofInterest, " and ", SyntenyGene, 
                 ": ", syntenyscaffoldCheck[j]))
  }
  # synteny distance check
  if(distanceChecking){
    if(borderingexon && !is.na(syntenydistanceCheck[j])){
      print(paste0("      QC synteny distance check for ", 
                   exonGeneofInterest, " and ", SyntenyGene, 
                   ": ", syntenydistanceCheck[j]))
    }
  } else {
    syntenydistanceCheck[j] <- NA
  }
  # quality score check
  if(exonscaffoldCheck[j]){
    bestqualityscoreCheck[j] <- sum(bestscoreexons$seqid == BestScaffold[j]) == length(bestscoreexons$seqid)
  } else {
    bestqualityscoreCheck[j] <- FALSE
  }
  if(borderingexon && syntenyscaffoldCheck[j]){
    print(paste0("      QC best quality score check for ", 
                 exonGeneofInterest, " and ", SyntenyGene, 
                 ": ", bestqualityscoreCheck[j]))
  } else {
    print(paste0("      QC best quality score check for ", 
                 exonGeneofInterest, ": ", bestqualityscoreCheck[j]))
  }
}

print(paste0("All scaffolds present: ", unique(BestScaffold)))

# Overall Quality Checks
print("### Overall Quality Checks ###")
qualitychecks <- data.frame(row.names = species)

overall_strandednessCheck <- sum(strandednessCheck) == length(strandednessCheck)
print(paste0("Overall Strandedness Check: ", overall_strandednessCheck))
qualitychecks$strandedness_check <- overall_strandednessCheck

overall_strandpatternCheck <- (sum(strandpatternCheck[!is.na(strandpatternCheck)]) == 
                                 length(strandpatternCheck[!is.na(strandpatternCheck)]) 
                               && length(strandpatternCheck) != 0)
if(all(is.na(strandpatternCheck))){
  overall_strandpatternCheck <- NA 
}
print(paste0("Overall Strand Pattern Check: ", overall_strandpatternCheck))
qualitychecks$strandpattern_check <- overall_strandpatternCheck

overall_exonsyntenyscaffoldCheck <- (sum(exonscaffoldCheck) == length(exonscaffoldCheck))
print(paste0("Overall Exon Shared Scaffold Pattern Check: ", overall_exonsyntenyscaffoldCheck))
qualitychecks$exonscaffolds_check <- overall_exonsyntenyscaffoldCheck

overall_internalsyntenyscaffoldCheck <- length(unique(BestScaffold)) == 1
print(paste0("Overall Internal Shared Scaffold Check: ", overall_internalsyntenyscaffoldCheck))
qualitychecks$internalscaffolds_check <- overall_internalsyntenyscaffoldCheck

overall_borderingsyntenyscaffoldCheck <- sum(syntenyscaffoldCheck[!is.na(syntenyscaffoldCheck)]) == 
  length(syntenyscaffoldCheck[!is.na(syntenyscaffoldCheck)]) 
if(all(is.na(syntenyscaffoldCheck))){
  overall_borderingsyntenyscaffoldCheck <- NA 
}
print(paste0("Overall Synteny Shared Scaffold Check: ", overall_borderingsyntenyscaffoldCheck))
qualitychecks$syntenyscaffolds_check <- overall_borderingsyntenyscaffoldCheck

overall_syntenydistanceCheck <- sum(syntenydistanceCheck[!is.na(syntenydistanceCheck)]) == 
  length(syntenydistanceCheck[!is.na(syntenydistanceCheck)]) 
if(all(is.na(syntenydistanceCheck))){
  overall_syntenydistanceCheck <- NA 
}
print(paste0("Overall Synteny Distance Check: ", overall_syntenydistanceCheck))
qualitychecks$syntenydistance_check <- overall_syntenydistanceCheck

overall_bestqualityscoreCheck <- sum(bestqualityscoreCheck) == length(bestqualityscoreCheck)
print(paste0("Overall Best Quality Score Check: ", overall_bestqualityscoreCheck))
qualitychecks$bestscore_check <- overall_bestqualityscoreCheck

# adds information to csv
csv_path <- paste0(sub("[^/]*$", "", infocsv_path), paste0(GeneofInterest, "_qualitychecks.csv"))
if(!file.exists(csv_path)){
  qualitychecks_titles <- data.frame(species = character(),
                                     strandedness_check = logical(),
                                     strandpattern_check = logical(),
                                     exonscaffolds_check  = logical(),
                                     internalscaffolds_check = logical(),
                                     syntenyscaffolds_check = logical(),
                                     syntenydistance_check = logical(),
                                     bestscore_check = logical())
  write.csv(qualitychecks_titles, csv_path, row.names = FALSE)
}
write.table(qualitychecks, file = csv_path, append = TRUE, sep = ",", col.names = FALSE, quote = FALSE)

# removes files from downstream analysis according to quality checks
### CUSTOMIZABLE ACCORDING TO DESIRED QUALITY CHECKS
my.file.rename <- function(from, to) {
  todir <- dirname(to)
  if (!isTRUE(file.info(todir)$isdir)) dir.create(todir, recursive=TRUE)
  file.rename(from = from,  to = to)
}

# checks if selected quality checks are met
if(!("exonscaffolds_check" %in% filterby_checks)){
  filterby_checks <- append(filterby_checks, "exonscaffolds_check")
}

filter_qualitychecks <- qualitychecks |> select(all_of(filterby_checks))
if(!all(unlist(filter_qualitychecks) %in% TRUE)){
  my.file.rename(from = output_folder,
                 to = file.path(paste0(output_path, "_failed"), species))
}

