import os
import sys

nasa9_folder = sys.argv[1]
output = sys.argv[2]

skip = [
    'making_nasa9_issi.py',
    'nasa9_2002_E.txt',
    'nasa9_2002.pdf',
    'new_nasa9_2023.TXT',
    'new_nasa9.TXT',
]

sections = []
for fname in sorted(os.listdir(nasa9_folder)):
    if fname == os.path.basename(output) or fname in skip or not fname.endswith('.txt'):
        continue
    text = open(os.path.join(nasa9_folder, fname)).read().rstrip('\n')
    sections.append(f'{fname}\n{text}\n\n')

with open(output, 'w') as out:
    out.write(f'Number of species included: {len(sections)}\n')
    out.writelines(sections)

print(f'Created {output}: {len(sections)} species included')