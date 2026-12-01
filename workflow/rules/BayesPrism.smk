def count_samples(path):
    '''
    Number of samples in a count matrix: columns of the header minus the gene id column.
    Only the header line is read.
    '''
    opener = gzip.open if path.endswith(".gz") else open
    sep = "," if path.endswith((".csv", ".csv.gz")) else "\t"
    with opener(path, "rt", newline="") as handle:
        header = next(csv.reader((line for line in handle if not line.startswith("#")), delimiter=sep))
    return len(header) - 1

rule runBayesPrism00:
    '''
    Harmonise genes, filter the reference and build the prism object.
    '''
    retries: 3
    input:
        counts = lambda wc: DATASETS[wc.dataset],
        sce = lambda wc: config["references"][wc.reference]["sce"],
        LUT = config["LUT_input"]
    output:
        myPrism = temp(DIR_OUT + "{dataset}/{reference}/007_myPrism.rds")
    params:
        gene_id_type = config["gene_id_type"],
        ref = lambda wc: config["references"][wc.reference],
        species = config["species"],
        gene_groups_remove = config["gene_groups_remove"],
        exp_cells = config["exp_cells"],
        gene_biotypes_keep = config["gene_biotypes_keep"]
    conda:
        "../envs/bayesprism.yaml"
    log:
        "logs/{dataset}/{reference}/runBayesPrism00.log"
    benchmark:
        "benchmarks/{dataset}/{reference}/runBayesPrism00.txt"
    script:
        "../scripts/007_BayesPrism_00_bulk.R"

rule runBayesPrism01:
    '''
    run.prism. Not temp(): this is the expensive step.
    '''
    retries: 3
    input:
        myPrism = rules.runBayesPrism00.output.myPrism
    output:
        BPres = DIR_OUT + "{dataset}/{reference}/008_BPres.rds"
    # one core per bulk sample, up to 70: do not also set it in the profile, which would override this
    threads: lambda wildcards: min(count_samples(DATASETS[wildcards.dataset]), 70)
    conda:
        "../envs/bayesprism.yaml"
    log:
        "logs/{dataset}/{reference}/runBayesPrism01.log"
    benchmark:
        "benchmarks/{dataset}/{reference}/runBayesPrism01.txt"
    script:
        "../scripts/008_BayesPrism_01_bulk.R"

rule runBayesPrism02:
    '''
    Extract cell type fractions, their CV and the cell type specific expression.
    '''
    retries: 3
    input:
        BPres = rules.runBayesPrism01.output.BPres
    output:
        theta = DIR_OUT + "{dataset}/{reference}/theta_fraction.tsv",
        theta_cv = DIR_OUT + "{dataset}/{reference}/theta_cv.tsv",
        expression = DIR_OUT + "{dataset}/{reference}/list_expression.rds",
        dir_expression = directory(DIR_OUT + "{dataset}/{reference}/expression")
    conda:
        "../envs/bayesprism.yaml"
    log:
        "logs/{dataset}/{reference}/runBayesPrism02.log"
    benchmark:
        "benchmarks/{dataset}/{reference}/runBayesPrism02.txt"
    script:
        "../scripts/009_BayesPrism_02_bulk.R"
