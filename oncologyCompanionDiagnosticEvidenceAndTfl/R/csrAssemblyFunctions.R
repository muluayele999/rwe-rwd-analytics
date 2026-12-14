# csrAssemblyFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Places the production TFLs into a clinical study report section 14/16 draft.
#     buildCsrShell()        writes a Word shell with one heading, placeholder
#                            paragraph and named bookmark per TFL, as a medical
#                            writer's template would carry. Bookmark names come
#                            from config/tflShells.csv.
#     insertTflsIntoShell()  opens the shell with officer, moves the cursor to each
#                            bookmark and replaces the placeholder with the
#                            flextable or figure, followed by the standard footnote
#                            (population, SAP section, producing program, lock label).
#   The same insertion code works on a sponsor's own CSR template as long as the
#   bookmarks are present.
#
# Expected inputs
#   config/tflShells.csv, outputs/production/displays/*.csv,
#   outputs/production/figures/*.png, the lock manifest.
#
# Expected outputs
#   outputs/csr/csrSection14Shell.docx and outputs/csr/csrSection14Draft.docx, written by stage 05.
#
# How to run
#   Not run directly. Called by stage05_csrAssembly/insertTflsIntoCsrDraft.R.

buildCsrShell <- function(tflShells, parameters, shellPath) {
  document <- officer::read_docx()
  landscape <- officer::prop_section(page_size = officer::page_size(orient = "landscape"),
                                     page_margins = officer::page_mar(top = 0.7, bottom = 0.7, left = 0.7, right = 0.7))
  document <- officer::body_set_default_section(document, landscape)
  boldText <- function(text, size) officer::fpar(officer::ftext(text, officer::fp_text(bold = TRUE, font.size = size)))
  document <- officer::body_add_fpar(document, boldText(sprintf("Clinical Study Report %s", parameters$studyId), 16))
  document <- officer::body_add_fpar(document, boldText("Section 14 and 16: Tables, figures and listings", 13))
  document <- officer::body_add_par(document, parameters$studyTitle, style = "Normal")
  for (rowIndex in seq_len(nrow(tflShells))) {
    shell <- tflShells[rowIndex]
    document <- officer::body_add_break(document)
    document <- officer::body_add_fpar(document, boldText(sprintf("%s %s %s", tools::toTitleCase(shell$type), shell$tflId, shell$title), 12))
    document <- officer::body_add_par(document, sprintf("Population: %s", shell$population), style = "Normal")
    document <- officer::body_add_par(document, sprintf("[%s to be inserted here]", shell$tflId), style = "Normal")
    document <- officer::body_bookmark(document, shell$bookmark)
  }
  print(document, target = shellPath)
  invisible(shellPath)
}

displayFlextable <- function(displayTable) {
  table <- flextable::flextable(displayTable)
  table <- flextable::fontsize(table, size = 8, part = "all")
  table <- flextable::theme_booktabs(table)
  flextable::set_table_properties(table, width = 1, layout = "autofit")
}

insertTflsIntoShell <- function(shellPath, draftPath, tflShells, lockManifest) {
  document <- officer::read_docx(shellPath)
  insertedAt <- format(Sys.time(), "%Y-%m-%d %H:%M")
  for (rowIndex in seq_len(nrow(tflShells))) {
    shell <- tflShells[rowIndex]
    document <- officer::cursor_bookmark(document, shell$bookmark)
    footnote <- sprintf("SAP section %s. Program: %s. Data: %s locked %s. Generated %s.",
                        shell$sapSection, shell$productionProgram, lockManifest$lockLabel, lockManifest$lockedAt, insertedAt)
    if (shell$type == "figure") {
      document <- officer::body_add_img(document, src = file.path(projectFolders$productionFigures, paste0(shell$tflId, ".png")),
                                        width = 8, height = 5, pos = "on")
    } else {
      displayTable <- data.table::fread(file.path(projectFolders$productionDisplays, paste0(shell$tflId, ".csv")),
                                        colClasses = "character", na.strings = NULL)
      document <- flextable::body_add_flextable(document, displayFlextable(displayTable), pos = "on")
    }
    document <- officer::body_add_par(document, footnote, style = "Normal")
  }
  print(document, target = draftPath)
  invisible(draftPath)
}
