rule runBayesPrism00:
    '''
    Harmonise genes, filter the reference and build the prism object.
    '''
    input:
        counts = lambda wc: DATASETS.loc[wc.dataset, "counts"],
        sce = lambda wc: config["references"][wc.reference]["sce"],
        LUT = config["LUT_input"]
    output:
        myPrism = temp(DIR_OUT + "{dataset}/{reference}/007_myPrism.rds")
    params:
        renv_project = config["renv_project"],
        gene_id_type = config["gene_id_type"],
        ref = lambda wc: config["references"][wc.reference],
        species = config["species"],
        gene_groups_remove = config["gene_groups_remove"],
        exp_cells = config["exp_cells"],
        gene_biotypes_keep = config["gene_biotypes_keep"]
    conda:
        config["conda_env"]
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
    input:
        myPrism = rules.runBayesPrism00.output.myPrism
    output:
        BPres = DIR_OUT + "{dataset}/{reference}/008_BPres.rds"
    params:
        renv_project = config["renv_project"]
    threads: 8
    conda:
        config["conda_env"]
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
    input:
        BPres = rules.runBayesPrism01.output.BPres
    output:
        theta = DIR_OUT + "{dataset}/{reference}/theta_fraction.tsv",
        theta_cv = DIR_OUT + "{dataset}/{reference}/theta_cv.tsv",
        expression = DIR_OUT + "{dataset}/{reference}/list_expression.rds",
        dir_expression = directory(DIR_OUT + "{dataset}/{reference}/expression")
    params:
        renv_project = config["renv_project"]
    conda:
        config["conda_env"]
    log:
        "logs/{dataset}/{reference}/runBayesPrism02.log"
    benchmark:
        "benchmarks/{dataset}/{reference}/runBayesPrism02.txt"
    script:
        "../scripts/009_BayesPrism_02_bulk.R"
