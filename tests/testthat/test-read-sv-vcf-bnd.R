test_that("paired BND mates are read as one SV, unpaired BNDs are kept", {
    skip_if_not_installed("StructuralVariantAnnotation")
    skip_if_not_installed("VariantAnnotation")

    vcf <- tempfile(fileext = ".vcf")
    on.exit(unlink(vcf))
    hdr <- c(
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr5,length=181538259>",
        "##contig=<ID=chr12,length=133275309>",
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
        '##INFO=<ID=MATEID,Number=.,Type=String,Description="Mate">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    )
    rec <- function(chrom, pos, id, alt, mate) {
        info <- if (is.na(mate)) "SVTYPE=BND" else paste0("SVTYPE=BND;MATEID=", mate)
        paste(chrom, pos, id, "N", alt, 999, "PASS", info, sep = "\t")
    }
    body <- c(
        # paired inter-chromosomal junction: two mate records
        rec("chr12", 37605862, "B1:0", "]chr5:46709209]N", "B1:1"),
        rec("chr5", 46709209, "B1:1", "]chr12:37605862]N", "B1:0"),
        # paired intra-chromosomal junction (a deletion written as BND)
        rec("chr1", 2698267, "B2:0", "]chr1:2752513]N", "B2:1"),
        rec("chr1", 2752513, "B2:1", "N[chr1:2698267[", "B2:0"),
        # single record with no mate (Sniffles2/ONT style)
        rec("chr1", 10000000, "B3", "N[chr12:50000000[", NA)
    )
    writeLines(c(hdr, body), vcf)

    sv <- suppressMessages(read_sv_vcf(vcf, genome = "hg38", min_sv_size = 1000))
    ends <- paste(pmin(paste(sv@chrom1, sv@pos1), paste(sv@chrom2, sv@pos2)),
                  pmax(paste(sv@chrom1, sv@pos1), paste(sv@chrom2, sv@pos2)))

    expect_equal(length(sv@sv_id), 3)
    expect_false(any(duplicated(ends)))
    expect_true(any(sv@chrom1 == "1" & sv@pos1 == 10000000 |
                    sv@chrom2 == "1" & sv@pos2 == 10000000))
})

test_that("BND strands follow the StructuralVariantAnnotation convention", {
    vcf <- tempfile(fileext = ".vcf")
    on.exit(unlink(vcf))
    writeLines(c(
        "##fileformat=VCFv4.2",
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "chr1\t1000\tA\tN\tN[chr1:9000[\t.\tPASS\tSVTYPE=BND",  # deletion
        "chr1\t1000\tB\tN\t]chr1:9000]N\t.\tPASS\tSVTYPE=BND",  # duplication
        "chr1\t1000\tC\tN\tN]chr1:9000]\t.\tPASS\tSVTYPE=BND",  # h2h inversion
        "chr1\t1000\tD\tN\t[chr1:9000[N\t.\tPASS\tSVTYPE=BND",  # t2t inversion
        "chr1\t1000\tE\tN\tN[chr5:9000[\t.\tPASS\tSVTYPE=BND"   # translocation
    ), vcf)
    sv <- OncoImplexus:::.read_unpaired_bnd_from_vcf(vcf)
    expect_equal(sv@strand1, c("+", "-", "+", "-", "+"))
    expect_equal(sv@strand2, c("-", "+", "+", "-", "-"))
    expect_equal(sv@SVtype, c("DEL", "DUP", "h2hINV", "t2tINV", "TRA"))
})
