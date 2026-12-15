#!/usr/bin/env python
# Plots a volcano plot for a given DESeq2 DGE output.

import numpy as np
import polars as pl
import matplotlib.pyplot as plt


# Read DGE results from the dgeTable variable. NA values, i.e. transcripts
# skipped by DESeq2, are read as nulls.
dge_df = pl.read_csv(
    '${dgeTable}',
    null_values = 'NA',
    separator='\\t'
)

# Treat missing padj values as non-significant (1.0) and clip padj from below
# to avoid infinite -log10(padj) values for padj equal to 0.
dge_df = dge_df.with_columns(
    pl.col('padj')
    .fill_null(1.0)
    .clip(lower_bound=1e-300)
)

# Split the results into significant and non-significant ones, using the given
# thresholds provided in the lfcCutOff and alpha variables. Rows with missing
# log2FoldChange values fall into neither of the groups.
expr = ( pl.col('log2FoldChange').abs() >= ${lfcCutOff} ) & \\
       ( pl.col('padj') <= ${alpha} )

dge_df_neg = dge_df.filter( ~expr )
dge_df_pos = dge_df.filter(  expr )

# Prepare the figure and the axes with a dotted grid.
fig = plt.figure(figsize=(5,4), facecolor='white', dpi=100)
ax = fig.add_axes([0.14, 0.13, 0.80, 0.78])
ax.grid(linestyle=':', linewidth=0.5)

# Plot log2FoldChange vs. -log10(padj): non-significant results in grey,
# significant ones in crimson.
ax.scatter(
    dge_df_neg['log2FoldChange'],
    -1 * np.log10( dge_df_neg['padj'] ),
    s=10.0, facecolor='lightgray', edgecolor='black',
    linewidth=0.2, alpha=0.5
)
ax.scatter(
    dge_df_pos['log2FoldChange'],
    -1 * np.log10( dge_df_pos['padj'] ),
    s=10.0, facecolor='crimson', edgecolor='black',
    linewidth=0.2, alpha=0.5
)

# Set the title and the axis labels.
ax.set_title('Volcano plot', fontsize=12.0)
ax.set_xlabel('Log\$_{2}\$foldChange')
ax.set_ylabel(r'\$-\\mathrm{Log}_{10}padj\$')

# Set the axis ranges: the x axis symmetric around 0 and rounded up to the
# nearest integer, the y axis rounded up to the nearest multiple of 10.
xrng = dge_df['log2FoldChange'].abs().max()
xrng = np.ceil(xrng)
ax.set_xlim(-xrng, xrng)

yrng = -1 * np.log10( dge_df['padj'].min() )
yrng = np.ceil(yrng/10) * 10
ax.set_ylim(0, yrng)

# Save the plot to the dgeplot.png file.
fig.savefig('dgeplot.png', transparent=False, dpi=300)

