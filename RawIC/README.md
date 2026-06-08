## Notes Regarding the Software

### Name
RawIC

### Version
1.0

### Copyright
Copyright :copyright: 2025-2026 Lars Sommer Jermiin. All rights reserved.

### Licence
__RawIC__ is free software published under the GNU General Public License version 3 (GNU GPLv3). You can use it, redistribute it, or modify it under the terms of the version of this license, as published by the Free Software Foundation, or under a later version.

### Warning
__RawIC__ is distributed under GNU GPLv3 in the hope that it will be useful, but it is distributed WITHOUT ANY WARRANTY, including without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of GNU GPLv3 along with the source code of RawIC; if not, then see <https://www.gnu.org/licenses/>.

### Author
Lars Sommer Jermiin

### Addresses
1. School of Mathematical & Statistical Sciences, University of Galway, Galway, H91 TK33, Ireland
2. Research School of Biology, Australian National University, Canberra, ACT 2601, Australia
3. Leibniz Institute for the Analysis of Biodiversity Change, Adenauerallee 127, 53113 Bonn, Germany

### Contacts
- lars.jermiin [at] universityofgalway.ie
- lars.jermiin [at] anu.edu.au

### Date begun
20 December, 2025

### Date of last update
8 June, 2026

### Purpose
__RawIC__ is designed to compute raw information content for a multi-gene (MG) multiple sequence alignment (MSA). 

### Input files
In practice, the data should be stored in two files:
1. A text file with FASTA formatted sequences of nucleotides or amino acids.
2. a text file with the partitions of the sequences in the first file.

### Data formats
The first file is a standard text file with sequences of characters stored in the FASTA format:
- For nucleotides, the characters A, C, G, T, and U will be treated as unambiguous nucleotides (all other characters will be treated as ambiguous characters).
- For amino acids, the characters A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, and Y will be treated a unambiguous nucleotides (all other characters will be treated as ambiguous characters).

The second file is a standard text file with partitions of the nucleotides or amino acids into bins. A typical file may contain lines like the following:

 charset gene11349g = 1 - 151; \
 charset gene11350g = 152 - 371; \
 charset gene11351g = 372 - 1013;

Here the first word signifies that the following defines a character set, in the first instance called gene11349g. After the equal sign ('='), the two numbers indicate the first and last site of the partition. The syntax is used used by other software packages (e.g., MARE: <https://gitlab.leibniz-lib.de/adonath/mare/>).

### Compile
On a computer running UNIX, Linux, or MacOS, open a terminal and type (on the command line):

&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; g++ rawic_v1.0.cpp -o rawic -O3 -Wall

Alternatively, use the Makefile that is distributed with the source code.

### Help
Simply type rawic in the command line, and follow the directions.

### Status
Software complete.

### Questions, bug reports, and suggestions
Contact the author.

### Citation
Jermiin LS, Wong TKF, Kalyaanamoorthy S, Meusemann K, Yeates DK. 2026. Improving the transparency, reproducibility, and accountability of multiple sequence alignment. _Methods in Molecular Biology_ XXX, YYY-ZZZ (in press).