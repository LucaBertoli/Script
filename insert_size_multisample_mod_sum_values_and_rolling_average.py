##plot the insert size histogram (with optional meaan/median/mode), it must be run by using as input file the output metrics of Picard CollectInsertSizeMetrics.

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import sys
import pandas as pd



## modify the following list to set the colors of the different samples, in the same order as the input files
colori_matplotlib = [
    "r", "r", "r", "r", 
    "cyan", "cyan", "cyan", "cyan", 
    "m", "m", "m", "m", "m", "m", "m", "m", 
]

###### Open tsv files
fig, ax1 = plt.subplots(figsize=(8, 4))

hist_data_list = []
metrics_list = []


# Cycle the input files
for i in range(1, len(sys.argv)):
    file_path = sys.argv[i]

    with open(file_path, 'r') as file:
        lines = file.readlines()

    # Extract the mean, median and mode insert size
    for line in lines:
        if line.startswith('## METRICS CLASS'):
            metrics_line = line
        elif line.startswith('## HISTOGRAM'):
            histogram_start_idx = lines.index(line) + 1
            break

    metrics_data = lines[lines.index(metrics_line) + 2]
    metrics_values = metrics_data.split('\t')
    median_insert_size = int(metrics_values[0])
    mean_insert_size = float(metrics_values[5])
    mode_insert_size = float(metrics_values[1])
    metrics_list.append((median_insert_size, mean_insert_size, mode_insert_size))

    # Extract the histogram data
    histogram_data = lines[histogram_start_idx + 1:] #skip the histogram header line
    insert_sizes = []
    counts = []

    # cycles the histogram, creates two lists and sums the fr and rf counts if both present. 
    for data in histogram_data:
        if not data.strip():
            continue
        try:
            parts = data.split()
            size = int(parts[0])
            if len(parts) == 2:
                count = int(parts[1])
            elif len(parts) == 3:
                count = int(parts[1]) + int(parts[2])
            else:
                continue
            insert_sizes.append(size)
            counts.append(count)
        except ValueError:
            continue

    counts_series = pd.Series(counts)
    #computes a smoothing rolling average with window of 20
    rolling_average = counts_series.rolling(window=20, min_periods=1).mean()

    hist_data_list.append((insert_sizes, rolling_average))

    # Determina i limiti degli assi X e Y
    x_min = min(min(insert_sizes) for insert_sizes, counts in hist_data_list)
    x_max = max(max(insert_sizes) for insert_sizes, counts in hist_data_list)
    y_max = max(max(counts) for insert_sizes, counts in hist_data_list)

    # Sets the bin width and boundaries
    ##MODIFY TO SET THE BIN WIDTH
    bin_width = 1
    bins = range(x_min, x_max + bin_width, bin_width)
    line_legends = []
    line_labels = []

    ## fixing the legend labels, MODIFY TO SET THE LABELS ACCORDING TO THE SAMPLES
    line_legends.append(Patch(color='r'))
    line_labels.append("IlluminaPrep")
    line_legends.append(Patch(color='cyan'))
    line_labels.append("SeqWell TnX")
    line_legends.append(Patch(color='m'))
    line_labels.append("Twist")
    for j, (insert_sizes, counts) in enumerate(hist_data_list):

        # Plot the lines for the means
        mean_line = ax1.axvline(metrics_list[j][1], color=colori_matplotlib[j], linestyle='solid', linewidth=1.5, label=f'Mean Insert Size: {metrics_list[j][1]:.2f}')
        line_legends.append(mean_line)
        line_labels.append(f'Mean: {metrics_list[j][1]:.2f}')

        # Plot the lines for the medians
        median_line = ax1.axvline(metrics_list[j][0], color=colori_matplotlib[j], linestyle='dashed', linewidth=1.5, label=f'Median Insert Size: {metrics_list[j][0]}')
        line_legends.append(median_line)
        line_labels.append(f'Median: {metrics_list[j][0]}')

        # Plot the lines for the modes
        mode_line = ax1.axvline(metrics_list[j][2], color=colori_matplotlib[j], linestyle='dashdot', linewidth=1.5, label=f'Mode Insert Size: {metrics_list[j][2]:.2f}')
        line_legends.append(mode_line)
        line_labels.append(f'Mode: {metrics_list[j][2]:.2f}')


        ##USE THIS LINE TO PLOT A LINE HISTOGRAM
        ax1.hist(insert_sizes, bins=bins, weights=counts, edgecolor=colori_matplotlib[j], histtype='step', linewidth=1.5, fill=False)

        ##TO PLOT A FILLED HISTOGRAM USE THIS LINE INSTEAD
        # ax1.hist(insert_sizes, bins=bins, weights=counts, color=colori_matplotlib[j], histtype='step', fill=True, alpha=0.4)


    ## Set axis limits and labels
    ax1.set_xlim([0, 1000])
    ax1.set_ylim([0, 850000])

    ax1.set_xlabel('Insert Size (bp)')
    ax1.set_ylabel('Number of Fragments')
    ax1.ticklabel_format(style='plain')

    ## Set plot title
    ax1.set_title('Insert Size Histogram (smoothing rolling average)')

    plt.legend(line_legends, line_labels, loc='upper right', bbox_to_anchor=(1, 1), fontsize='small', prop={'size': 10})


##set the output name
plt.savefig('insert_size_hist.png')
plt.show()
