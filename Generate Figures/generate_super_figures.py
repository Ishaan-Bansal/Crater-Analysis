import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# Load the data

# Filter data for specific dates
data = pd.read_csv('Process Crater/Results/final.csv')

# dates_to_include = ['2023_08_07', '2023_09_07']
# data = data[data['Date'].isin(dates_to_include)]

# # Define plot configurations
# plot_configs = {
#     'Depth (mm)': ['Chamber Pressure (Torr)', 'Nozzle Height (h/D)', 'Flow Rate (g/s)'],
#     'Diameter (mm)': ['Chamber Pressure (Torr)', 'Nozzle Height (h/D)', 'Flow Rate (g/s)'],
#     'Volume (mm^3)': ['Chamber Pressure (Torr)', 'Nozzle Height (h/D)', 'Flow Rate (g/s)']
# }

# # Function to create individual plots
# def create_plots(data, group_by_cols, title_suffix=''):
#     grouped = data.groupby(group_by_cols)
#     color_map = {group: color for group, color in zip(grouped.groups.keys(), sns.color_palette("hsv", n_colors=len(grouped)))}
    
#     for measure, variables in plot_configs.items():
#         for variable in variables:
#             fig, ax = plt.subplots(figsize=(8, 5))
#             for group_keys, group in grouped:
#                 sns.scatterplot(ax=ax, x=variable, y=measure, data=group, color=color_map[group_keys], label=f'{group_keys}')
#             lgd = ax.legend(loc='center left', fontsize='x-small', title="Legend", title_fontsize='10',bbox_to_anchor=(1, 0.5))
#             tit = ax.set_title(f'{measure} vs. {variable}')
#             ax.grid(alpha=0.5)
#             text = variable.replace('/', '')
#             fig.savefig(f'Figures/{measure}_{text}', bbox_extra_artists=(lgd,), bbox_inches='tight')

# # Create plots without date
# # create_plots(data, ['Chamber Pressure (Torr)', 'Nozzle Height (h/D)', 'Flow Rate (g/s)'])

# # Create plots with date
# create_plots(data, ['Chamber Pressure (Torr)', 'Nozzle Height (h/D)', 'Flow Rate (g/s)', 'Date'], title_suffix="dates")

# plt.show()

# Setting up the plotting environment
sns.set_theme(style="whitegrid")

# Filter data for the new dates of interest
# dates_of_interest_updated = ['2023_08_07', '2023_09_07', '2024_04_24']
# filtered_data_updated = data[data['Date'].isin(dates_of_interest_updated)]


# Filter data for the flow rate of interest
filtered_data_updated = data[(data['Flow Rate (g/s)'].isin([8.6])) & 
                             ~((data['Chamber Pressure (Torr)'] == 6.0) & (data['Nozzle Height (h/D)'] == 3))]

# Add a 'Test Case' label for clearer graph labels
filtered_data_updated['Test Case'] = filtered_data_updated[['Chamber Pressure (Torr)', 'Nozzle Height (h/D)', 'Flow Rate (g/s)']].apply(
    lambda x: f"{x['Chamber Pressure (Torr)']}, {x['Nozzle Height (h/D)']}, {x['Flow Rate (g/s)']}", axis=1)

# Split data into two groups based on chamber pressure
data_005 = filtered_data_updated[filtered_data_updated['Chamber Pressure (Torr)'] == 0.05].sort_values(by='Nozzle Height (h/D)')
data_60 = filtered_data_updated[filtered_data_updated['Chamber Pressure (Torr)'] == 6.0].sort_values(by='Nozzle Height (h/D)')
# data_60.drop(0)
# print(data_60)

# Concatenate the sorted data
sorted_data = pd.concat([data_005, data_60])

# Setting up the plotting environment
sns.set_theme(style="whitegrid")

# Plotting the data
plt.figure(figsize=(14, 8))
plt.rcParams.update({'font.size': 100, 'font.family' : 'Times New Roman'})
# bar_plot = sns.barplot(data=sorted_data, x='Test Case', y='Volume (mm^3)', 
                    #    palette=['blue' if x == 0.05 else 'red' for x in sorted_data['Chamber Pressure (Torr)']])
bar_plot = sns.barplot(data=data_005, x='Test Case', y='Volume (mm^3)', 
                       color='blue')
bar_plot = sns.barplot(data=data_60, x='Test Case', y='Volume (mm^3)', 
                       color='red')
plt.title('Crater Volume for Each Test Case')
plt.xlabel('Test Case [Chamber Pressure (mTorr), Nozzle Height (h/D), Flow Rate (g/s)]')
plt.ylabel(r'Average Crater Volume ($mm^3$)')
plt.xticks(rotation=45)
plt.legend().remove()
plt.tight_layout()
plt.show()