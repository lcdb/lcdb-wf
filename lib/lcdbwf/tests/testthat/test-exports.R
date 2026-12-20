test_that('Excel export creates its output directory without clustering', {
  directory <- tempfile('lcdbwf-export-')
  on.exit(unlink(directory, recursive=TRUE), add=TRUE)
  file <- file.path(directory, 'final_clusters', 'consolidated_results.xlsx')

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData=matrix(c(10L, 20L), nrow=1,
                     dimnames=list('gene1', c('sample1', 'sample2'))),
    colData=data.frame(row.names=c('sample1', 'sample2')),
    design=~1
  )
  DESeq2::sizeFactors(dds) <- c(1, 1)
  res_list <- list(contrast=list(
    label='Example contrast', dds='example',
    res=data.frame(gene='gene1', baseMean=15, padj=0.5)
  ))

  expect_false(dir.exists(dirname(file)))
  exported_excel(res_list, list(example=dds), file=file)
  expect_true(file.exists(file))
  expect_identical(openxlsx::getSheetNames(file), 'contrast')
  data <- openxlsx::read.xlsx(file)
  expect_identical(data$gene, 'gene1')
  expect_equal(data$normcounts_.sample1, 10)

  # Existing output directories and overwriting a workbook remain supported.
  expect_silent(exported_excel(res_list, list(example=dds), file=file))
})
