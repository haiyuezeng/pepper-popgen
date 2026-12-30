# python sample_extract.py -input groupfile.txt -out samplefile
import pandas as pd
import argparse

def generate_groupfile(input_file, output_file, num_iterations, num_samples):
    sample_table = pd.read_csv(input_file, sep='\t', header=None, names=['ID', 'Population'])
    
    for i in range(1, num_iterations + 1):
        sampled_data = pd.DataFrame()
        for population in sample_table['Population'].unique():
            # Ensure each population has at least 8 samples
            if (sample_table['Population'] == population).sum() < num_samples:
                print(f"Population {population} does not have enough samples. Skipping iteration {i}.")
                continue

            # Randomly sample 8 individuals from each population
            sampled_population = sample_table[sample_table['Population'] == population].sample(num_samples)
            sampled_data = pd.concat([sampled_data, sampled_population])

        # Save the sampled data to a groupfile
        output_iteration = f"{output_file}_iteration_{i}.txt"
        sampled_data.to_csv(output_iteration, sep='\t', index=False, header=False)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Randomly sample 8 individuals from each population for multiple iterations.')
    parser.add_argument('-input', type=str, help='Input file with sample information (ID and Population)', required=True)
    parser.add_argument('-out', type=str, help='Output file prefix for sampled groupfiles', required=True)
    parser.add_argument('-num_iterations', type=int, help='Number of iterations', default=20)
    parser.add_argument('-num_samples', type=int, help='Number of samples to randomly select from each population', default=8)
    
    args = parser.parse_args()
    
    generate_groupfile(args.input, args.out, args.num_iterations, args.num_samples)
