# This script reads a VCF file, computes the Variant Allele Frequency (VAF) for each variant per sample,
# and generates scatterplots and histograms of VAF distributions for each sample.

import matplotlib.pyplot as plt
import pysam
import argparse
import os
import sys

# VCF path
vcf_file = sys.argv[1]

print(f"Processing VCF file: {vcf_file}")

# Open the VCF file and compute the sample number
vcf = pysam.VariantFile(vcf_file)
print(f"Number of samples: {len(vcf.header.samples)}")

# Iterate through each sample 
for sample in vcf.header.samples:
    print(f"Processing sample: {sample}")
    variants = []
    vafs = []

    # reopen the VCF file to reset the iterator
    vcf = pysam.VariantFile(vcf_file)

    # iterate through each record in the VCF
    for record in vcf:
        # extract the AD field for the sample
        sample_data = record.samples[sample]
        ad = sample_data.get('AD')
        
        # compute the VCF if the AD field is available
        if ad and all(a is not None for a in ad) and len(ad) > 1:
            ref_count = ad[0]
            alt_count = ad[1]
            if (ref_count + alt_count) > 0:
                vaf = alt_count / (ref_count + alt_count)
                vafs.append(vaf)
                # variant identification code: chr:pos_ref>alt
                variant_id = f"{record.chrom}:{record.pos}_{record.ref}>{','.join(record.alts)}"
                variants.append(variant_id)

    # Creates a subplot with scatterplot and histogram
    if vafs:
        fig, axs = plt.subplots(2, 1, figsize=(12, 10), gridspec_kw={'height_ratios': [2, 1]})

        # Scatterplot
        axs[0].scatter(range(len(vafs)), vafs, alpha=0.7, s=0.5)
        axs[0].set_xlabel('Variante')
        axs[0].set_ylabel('VAF (Variant Allele Frequency)')
        axs[0].set_title(f'Scatterplot VAF per {sample}')
        axs[0].set_xticks(range(0, len(vafs), max(1, len(vafs)//10)))
        axs[0].tick_params(axis='x', rotation=90)
        axs[0].grid(True)

        # Istogramma
        vafs = [vaf for vaf in vafs if 0 < vaf < 1]
        axs[1].hist(vafs, bins=100, alpha=0.7, color='blue', edgecolor='black')
        axs[1].set_xlabel('VAF (Variant Allele Frequency)')
        axs[1].set_ylabel('Numero di varianti')
        axs[1].set_title('Distribuzione VAF')

        plt.tight_layout()
        plt.savefig(f"{sample}_VAF_subplot.png")
        plt.close()
