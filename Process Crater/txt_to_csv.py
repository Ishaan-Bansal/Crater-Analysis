import csv
import os

def convert_to_csv(folder_path, output_file):
    with open(output_file, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        
        # Get a list of all files in the folder
        files = [f for f in os.listdir(folder_path) if os.path.isfile(folder_path+"/"+f)]

        folders = [f for f in os.listdir(folder_path) if os.path.isdir(folder_path+"/"+f)]
        
        # Loop through each file
        for file_name in files:
            if file_name.endswith('.txt'):
                file_path = os.path.join(folder_path, file_name)

                # Read the file contents
                with open(file_path, 'r') as file:
                    content = file.read()
                    
                    # Split the content by commas
                    parts = content.split(',')
                    
                    # Remove the first part (before the first colon)
                    cleaned_parts = [file_name.with_suffix('')]
                    for part in parts:
                        split_part = part.split(':', 1)
                        if len(split_part) > 1:
                            cleaned_parts.append(split_part[1].strip())
                    
                    # Write the cleaned parts as a row in the CSV file
                    writer.writerow(cleaned_parts)

        for folder in folders:
            # print(folder)
            folder_files = [f for f in os.listdir(folder_path+"/"+folder) ]
            # Loop through each file
            for file_name in folder_files:
                if file_name.endswith('.txt'):
                    file_path = os.path.join(folder_path+"/"+folder, file_name)
                    
                    # Read the file contents
                    with open(file_path, 'r') as file:
                        content = file.read()
                        
                        # Split the content by commas
                        parts = content.split(',')
                        
                        # Remove the first part (before the first colon)
                        cleaned_parts = [file_name[:-4]]
                        for part in parts:
                            split_part = part.split(':', 1)
                            if len(split_part) > 1:
                                cleaned_parts.append(split_part[1].strip())
                        
                        # Write the cleaned parts as a row in the CSV file
                        writer.writerow(cleaned_parts)
    
    print('Conversion completed successfully.')

# Provide the folder path containing the text files
folder_path = 'Results/'

# Provide the output CSV file path
output_file = 'Results/analysis_comb.csv'

# Call the function to convert the text files to CSV
convert_to_csv(folder_path, output_file)
