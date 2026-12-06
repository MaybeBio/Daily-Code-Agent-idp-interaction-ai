import random

# Define the 20 standard amino acids
amino_acids = "ACDEFGHIKLMNPQRSTVWY"

# Set seed for reproducibility
random.seed(427)

# Generate a random sequence of 200 amino acids
random_seq = "".join(
    random.choices(amino_acids, k=200)
)

# Save as FASTA
with open("Random.fasta", "w") as file:
    file.write(">Random_200aa\n")
    file.write(random_seq + "\n")

# Display results
print("Random protein sequence:", random_seq)
print("Length:", len(random_seq))
