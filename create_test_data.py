import gzip

# Create minimal valid FASTQ files for testing
for i in range(1, 3):
    with gzip.open(f'test_data/reads_{i}.fq.gz', 'wt') as f:
        for j in range(100):
            seq = 'ACGT' * 50
            f.write('@read{j}/1\n')
            f.write(seq + '\n')
            f.write('+\n')
            f.write('I' * len(seq) + '\n')
print('Created dummy FASTQ files')
