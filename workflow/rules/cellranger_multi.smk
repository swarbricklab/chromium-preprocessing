# This smk file contains rules for running 'cellranger multi' on multiple captures

# 'cellranger multi' requires a 'multi config CSV' file
# Rather than hand-craft a CSV file for each individual capture, this workflow creates a
# CSV file for each capture dynamically, based on the global configuration

# These rules just assemble small text config files; run them on the controller
# rather than queuing a compute job for each.
localrules:
    select_libraries,
    create_ini,
    combine_dynamic_config,


# Create CSV section of multi config
# Select rows where 'fastq_id' matches {capture}
# Convert relative paths to absolute paths because cellranger can't handle relative paths
rule select_libraries:
    input:
        # ancient(): the table lists every capture of the run, so its file time says nothing
        # about this capture. Without it, an edit of the table (a capture added) or a fresh
        # checkout makes the table newer than the kept outputs and re-plans Cell Ranger for every
        # finished capture. A capture whose own rows change is re-run by deleting its outputs
        # or with --forcerun.
        csv=ancient(config['deps']['libraries'])
    output:
        csv=temp(out_dir/"csv/{capture}/libraries.csv")
    run:
        import pandas as pd
        import os
        with open(output.csv, "w") as csv:
            # Write [libraries] block based on 'libraries.csv'
            csv.write("[libraries]\n")
            df = pd.read_csv(input.csv)
            filtered_df = df[df["fastq_id"] == wildcards.capture].copy()
            filtered_df["fastqs"] = filtered_df["fastqs"].apply(
                lambda x: os.path.join(os.getcwd(), x)
            )
            filtered_df.to_csv(csv, index=False)
            csv.write("\n")

            # write '[samples]' block if HTO demux enabled
            if config['params']['extras'].get('hto', False):
                csv.write("[samples]\n")
                samples=captures.loc[captures['capture'] == wildcards.capture, ['hashtag','sample']]
                samples=samples.rename(columns={'sample': 'sample_id', 'hashtag': 'hashtag_ids'})
                samples.to_csv(csv, index=False)
                csv.write("\n")
            # write '[samples]' block if OCM demux enabled
            if config['params']['extras'].get('ocm', False):
                csv.write("[samples]\n")
                ocm=captures.loc[captures['capture'] == wildcards.capture, ['ocm_barcode_ids','sample']]
                ocm=ocm.rename(columns={'sample': 'sample_id', 'ocm_barcode_ids': 'ocm_barcode_ids'})
                ocm.to_csv(csv, index=False)
                csv.write("\n")
 

# Create INI section of multi config
rule create_ini:
    output:
        ini=temp(out_dir/"csv/config.ini")
    run:
        import os
        with open(output.ini, "w") as ini:
            for assay, ref_path in config["ref"].items():
                # Compare to list of assays found in libraries.csv
                if assay in assays:
                    # Convert to absolute path because cellranger multi can't handle relative paths
                    abs_path = os.path.abspath(ref_path)
                    ini.write("[{}]\n".format(assay))
                    ini.write("reference,{}\n".format(abs_path))
                    if assay in config["params"].keys():
                        for key, value in config["params"][assay].items():
                            ini.write("{},{}\n".format(key,value))
                    ini.write("\n")

# Combine INI section with libraries section
rule combine_dynamic_config:
    input:
        csv=rules.select_libraries.output.csv,
        ini=rules.create_ini.output.ini
    output:
        conf=temp(out_dir/"csv/{capture}/multi_config.csv")
    shell:
        """
        cat {input.ini} {input.csv} > {output.conf}
        """

# Run cellranger multi with dynamically generated config
rule cellranger_multi:
    input:
        conf=rules.combine_dynamic_config.output.conf
    output:
        cr_dir=temp(directory(out_dir/"tmp/{capture}"))
    envmodules:
        CELLRANGER_MODULE,
        "qsub/ext"
    log:
        "logs/chromium-preprocessing/cellranger_multi/{capture}.log"
    shell:
        """
        # Snakemake creates output directory but cellranger complains if directory already exists!
        # Check if directory exist
        if [ -d {output.cr_dir} ]; then
            # check if empty
            if [ -z "$(ls -A {output.cr_dir})" ]; then
                echo "Deleting empty directory {output.cr_dir}" > {log}
                rm -rf {output.cr_dir}
            fi
        fi
        cellranger multi \
            --output-dir {output.cr_dir} \
            --id {wildcards.capture} \
            --csv {input.conf} \
            --jobmode={resources.jobmode} \
            --overrides {resources.override} \
            --maxjobs {resources.maxjobs} \
            --jobinterval {resources.jobinterval} \
            --mempercore {resources.mempercore} \
            >> {log} 2>&1
        rm -rf {output.cr_dir}/SC_MULTI_CS
        """

