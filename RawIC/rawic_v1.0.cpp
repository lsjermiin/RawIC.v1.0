//-----------------------------------------------------------------------------
// Program name       : RawIC
//
// Source code        : rawic_v1.0.cpp
//
// Version            : See VERSION under DECLARATION OF EXTERNAL VARIABLES
//
// Author             : Lars S Jermiin
//
// Institutions       : School of Mathematical & Statistical Sciences
//                      University of Galway
//                      Galway, H91 TK33, Ireland
//
//                    : Research School of Biology
//                      Australian National University
//                      Canberra, ACT 2601, Australia
//
//                    : Leibniz Institute for the Analysis of Biodiversity Change
//                      Adenauerallee 127
//                      53113 Bonn, Germany
//
// Emails             : lars.jermiin [at] universityofgalway.ie
//                      lars.jermiin [at] anu.edu.au
//
// URL                : https://github.com/lsjermiin/RawIC
//
// Date begun         : 20 December, 2025
//
// Date modified      : 8 June, 2026
//
// Copyright          : Copyright © 2025-26 Lars Sommer Jermiin. All rights
//                      reserved.
//
//                      This program is free software: you can redistribute
//                      it or modify it under the terms of the GNU Genral
//                      Public License, as published by the Free Software
//                      Foundation, either version 3 of the License, or at
//                      at a later version.
//
//                      This program is distributed in the hope that it will
//                      be useful, but WITHOUT ANY WARRANTY; without even the
//                      implied warranty of MERCHANTABILITY or FITNESS FOR A
//                      PARTICULAR PURPOSE. See the GNU General Public License
//                      for more details.
//
//                      You should have received a copy of the GNU General Public
//                      License along with the source code of RawIC; if not, see
//                      <https://www.gnu.org/licenses/>.
//
// Summary            : RawIC is designed to compute raw information content
//                      for a multi-gene (MG) multiple sequence alignment (MSA).
//
//                      In practice, the data should be stored in two files:
//
//                        1. A text file with FASTA formatted sequences of
//                           nucleotides or amino acids.
//                        2. a text file with the partitions of the sequences
//                           in the first file.
//
//                      The first file is a standard text file with sequences
//                      of characters stored in the FASTA format.
//
//                      For nucleotides, the characters A, C, G, T, and U will be
//                      treated as unambiguous nucleotides (all other characters
//                      will be treated as ambiguous characters).
//
//                      For amino acids, the characters A, C, D, E, F, G, H, I,
//                      K, L, M, N, P, Q, R, S, T, V, W, and Y will be treated
//                      a unambiguous nucleotides (all other characters will be
//                      treated as ambiguous characters).
//
//                      The second file is a standard text file with partitions
//                      of the nucleotides or amino acids into bins. A typical
//                      file may contain lines like the following:
//
//                         charset gene11349g = 1 - 151 ;
//                         charset gene11350g = 152 - 371 ;
//                         charset gene11351g = 372 - 1013 ;
//
//                      Here the first word signifies that the following defines
//                      a character set, in the first instance called gene11349g.
//                      After the equal sign ('='), the two numbers indicate the
//                      first and last site of the partition. The syntax is used
//                      used by other software packages (e.g., MARE: Misof et al.
//                      (2013)).
//
//                      RawIC computes a data coverage representation matrix, B,
//                      where each element (b'_hi) represents the completeness
//                      score for partition h in sequence i. b'_hi takes values
//                      between 1.0 (best) and 0.0 (worst).
//
//                      RawIC also computes a vector of p_i values, representing
//                      the the average completeness score over all partitions
//                      in sequence i. p_i takes values between 1.0 (best) and
//                      0.0 (worst).
//
//                      RawIC also computes a vector of q_h values, representing
//                      the average completeness score over all sequences from
//                      partition h. q_h takes values between 1.0 (best) and
//                      0.0 (worst).
//
//                      RawIC also computes the average completeness score over
//                      all partitions and sequences (P). P takes values between
//                      1.0 (best) and 0.0 (worst).
//
//                      RawIC also computes a matrix of r_ij values, representing
//                      the proportions of partitions with unambiguous character
//                      states at homologous sites in the sub-MSA for sequences i
//                      and j. r_ij takes values between 1.0 (best) and 0.0 (worst).
//
//                      RawIC also produces two heat maps, one for the b'_hi values
//                      and one for the r_ij values, and a file with a summary of
//                      the relevant statistics, which may be used in a Minimum
//                      Reporting Standard for mG-MSAs.
//
//                      The output is summarised in a screen output as well as in
//                      nine files. Two of these files are R scripts for producing
//                      histograms from two other files.
//
//                      For further details regarding these files, see Jermiin et
//                      al. (2026).
//
// References         : Jermiin LS, Wong TKF, Kalyaanamoorthy S, Meusemann K,
//                      Yeates DK. 2026. Improving the transparency, reproducibility,
//                      and accountability of multiple sequence alignment. Methods
//                      in Molecular Biology XXX,YYY-ZZZ.
//
//                      Misof B, Meyer B, von Reumont BM, Kück P, Misof K,
//                      Meusemann K. 2013. Selecting informative subsets of sparse
//                      supermatrices increases the chance to find correct trees.
//                      BMC Bioinformatics 14, 348.
//
//-----------------------------------------------------------------------------

// LIST NAMES OF LIBRARIES USED
#include <cctype>   // isblank, toupper
#include <iomanip>  // fixed, setprecision
#include <string>   // stroul, empty, clear, push_back, size, erase
#include <vector>   // begin, end, size, push_back
#include <fstream>  // open files, close files
#include <iostream> // namespace

// LIST OF SHORTCUTS USED
using namespace std;

// DECLARATION OF EXTERNAL VARIABLES
const double VERSION(1.0);             // version number
vector<string> taxon;                  // 2D container for sequence names
vector<string> alignment;              // 2D container for sequence data
vector<string> genes;                  // 2D container for gene names
vector<unsigned long> partition_start; // 1D container for the start of partitions
vector<unsigned long> partition_end;   // 1D container for the end of partitions
vector<vector <float> > B_matrix;      // 2D container for presence/absence data (for individual sequences)
vector<vector <float> > R_matrix;      // 2D container for presence/absence data (for pairs of sequences)


// ========================
// DECLARATION OF FUNCTIONS
// ========================

// Read_Fasta_File() reads a text file with FASTA formatted DNA or protein and
// stores data in two externally defined containers: taxon and alignment
void Read_Fasta_File(string inname) {
    unsigned long columns(0);  // variable holding the number of columns in MG-MSA
    string str("");            // variable holding characters from input file
    string tmp("");            // variable holding temporary data for processing
    string seq("");            // variable holding temporary molecular sequence
    unsigned long counter(0);  // variable acting as a counter
    ifstream infile;
    
    // Attempt to open input file with MG-MSA
    infile.open(inname.c_str());
    
    // If input file cannot be located, report problem and abort the program
    if (!infile) {
        cerr << "ERROR: input file with MG-MSA not located" << endl << endl;
        exit(1);
    }
    
    // Otherwise, start processing the input file
    while (getline(infile, str)) {
        // If str contains characters (sequence name OR sequence)
        if (!str.empty()) {
            // Clear content from string called tmp
            tmp.clear();
            // Transfer characters in string called str to string called tmp
            for (string::size_type i = 0; i != str.size() && !isblank(str[i]); ++i) {
                tmp.push_back(str[i]);
            }
            if (tmp[0] != '>') {
                // tmp contains a sequence, so we add it to string called seq
                seq += tmp;
            } else {
                // tmp contains a sequence name
                if (seq.size() > 0) {
                    // Stores sequence in vector called alignment
                    alignment.push_back(seq);
                    // Stores the length of the first sequence
                    if (columns == 0)
                        columns = seq.size();
                    // Clears the string called seq
                    seq.clear();
                }
                // Erases the first character from name
                tmp.erase(tmp.begin());
                // Stores the sequence name in a vector
                taxon.push_back(tmp);
            }
            // Clears the string str before we read another line of text
            str.clear();
        }
    }
    // Store last sequence in vector
    if (seq.size() > 0) {
        alignment.push_back(seq);
    } else {
        cerr << "\nERROR: last sequence empty..." << endl << endl;
        infile.close();
        exit(1);
    }
    //Check whether the sequence names are unique
    for (vector<string>::const_iterator iter1 = taxon.begin(); iter1 != taxon.end(); ++iter1) {
        for (vector<string>::const_iterator iter2 = iter1 + 1; iter2 != taxon.end(); ++iter2) {
            if (*iter1 == *iter2) {
                cerr << "\nERROR: sequence name not unique -- look for " << *iter1 << endl << endl;
                infile.close();
                exit(1);
            }
        }
    }
    // Check whether the sequences have the same length
    for (vector<string>::const_iterator iter = alignment.begin()+1; iter != alignment.end(); ++iter) {
        ++counter;
        seq = *iter;
        if (seq.size() != columns) {
            cerr << "\nERROR: sequences 1 and " << counter + 1 << " differ in length!\n"  << endl << endl;
            infile.close();
            exit(1);
        }
    }
    infile.close();
} // END OF FUNCTION: Read_Fasta_File()


// Read_Partition_File() reads a text file with gene partitions and stores the
// data in three external variables: genes, partition_start, and partition_end
void Read_Partition_File(string inname) {
    unsigned count(0);         // counts number of blanks and commas in a string
    unsigned counter(0);       // location in the string called str
    unsigned long location(0); // location in the alignment
    bool inWord(false);        // remembers whether we are in a word or not
    string str("");            // string to hold characters from input
    string tmp("");            // string to hold data being processed
    string name("");           // string to hold name of partition
    string number("");         // string to hold digits of partition
    ifstream infile;

    // Attempt to open partition file for MG-MSA
    infile.open(inname.c_str());
    
    // If input file was not found, report problem and abort the program
    if (!infile) {
        cerr << "ERROR: input file with partitions for MG-MSA not found" << endl << endl;
        exit(1);
    }

    // Otherwise, start processing it
    while (getline(infile, str)) {
        count = 0;      // Set value to 0
        counter = 0;    // Set value to 0
        inWord = false; // Set value to false
        tmp.clear();    // Clear temporary string called tmp
        name.clear();   // Clear temporary string called name
        // Tests whether str is an non-empty string
        if (!str.empty()) {
            // Transfers word(s) in string called str to string called tmp
            // counts the number of words before '='
            for (string::size_type i = 0; i != str.size() && str[i] != '='; i++) {
                if (inWord == false) {
                    if (str[i] == ' ' || str[i] == ',' || str[i] == '\t') {
                        counter++;
                    } else {
                        count++;
                        inWord = true;
                        tmp = tmp + str[i];
                        counter++;
                    }
                } else {
                    if (str[i] != ' ' && str[i] != ',' && str[i] != '\t') {
                        tmp = tmp + str[i];
                        counter++;
                    } else {
                        if (count == 1) {
                            tmp = tmp + ' ';
                        }
                        inWord = false;
                        counter++;
                    }
                }
            }
            
            // Reports unexpected error in partition file and then aborts
            if (counter == str.size()) {
                cerr << "\nERROR: expected line with = before a pair of numbers" << endl;
                cerr << "       but found none..."  << endl << endl;
                exit(1);
            }
            
            // If string contains two words, then grab the second of these words
            if (count == 2) {
                // Transfers name of partition to string called names
                for (string::size_type i = tmp.find(' ') + 1; i != tmp.size(); i++) {
                    name = name + tmp[i];
                }
            }
            
            // Transfers name of partition to vector called genes
            genes.push_back(name);
            
            // Clears the content from string called tmp
            tmp.clear();
            
            // Transfers the start and end of the partition to a string called tmp
            for (string::size_type i = str.find('=') + 1; i != str.size(); i++) {
                // Ignores all blank spaces
                if(str[i] != ' ' && str[i] != '\t' && str[i] != ';') {
                    tmp = tmp + str[i];
                }
            }
            
            number.clear();
            // Transfers digits of start of partition to string called number
            for (string::size_type i = 0; i != tmp.size() && tmp[i] != '-'; i++) {
                number = number + tmp[i];
            }

            // Convert string of digits to unsigned long number
            location = stoul(number);
            
            // Transfer of number of first site of the partition
            partition_start.push_back(location);
            
            number.clear();
            // Transfer number of last site of the partition to string called tmp
            for (string::size_type i = tmp.find('-') + 1; i != tmp.size() && tmp[i] != ' ' && tmp[i] != ';'; i++) {
                number = number + tmp[i];
            }

            // Convert string with number to unsigned long number
            location = stoul(number);
            
            // Transfer of number of last site of the partition to partition_end
            partition_end.push_back(location);
        }
    }
    infile.close();
} // END OF FUNCTION: Read_Partition_File()


// B_Matrix_Generator() reads alignment, partition_start, and partition_end (all vectors).
// Based on data in these vectors, the function creates a 2D vector of float numbers, with
// each number representing the completeness score for partition x in taxon y. The scores
// are stored in an external variable called B_matrix
void B_Matrix_Generator(string datatype) {
    unsigned long counter(0); // Variable holding the number of unambiguous characters
    float completeness(0.0);  // Completeness score for gene x
    vector<float> seq_data;   // 1D container for completeness scores of

    // If datatype is DNA, then proceed
    if (toupper(datatype[0]) == 'D') {
        // For each sequence in the MG-MSA
        for (vector<vector<int> >::size_type iter1 = 0; iter1 != alignment.size(); iter1++) {
            // For each partition in this sequence
            for (vector<vector<int> >::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
                counter = 0; // reset counter for every partition considered
                // For every site in the partition considered
                for (vector<unsigned long>::size_type i = (partition_start[iter2] - 1); i != partition_end[iter2]; i++) {
                    switch (toupper(alignment[iter1][i])) {
                        case 'A': counter++; break;
                        case 'C': counter++; break;
                        case 'G': counter++; break;
                        case 'T': counter++; break;
                        case 'U': counter++; break;
                        default: break; // In case of other characters
                    }
                }
                // Compute the completeness score for the partition considered
                completeness = counter/(float)(partition_end[iter2] - (partition_start[iter2] - 1));
                // Store the completeness score for the partition considered
                seq_data.push_back(completeness);
            }
            // Store the vector of completeness scores for the sequence considered
            B_matrix.push_back(seq_data);
            // Clear the vector of completeness scores for the sequence considered
            // before we move to the next sequence in the MG-MSA
            seq_data.clear();
        }
    } else { // If datatype is protein, then proceed
        // For each sequence in the MG-MSA
        for (vector<vector<int> >::size_type iter1 = 0; iter1 != alignment.size(); iter1++) {
            // For each partition in this sequence
            for (vector<vector<int> >::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
                counter = 0; // reset counter for every partition considered
                // For every site in the partition considered
                for (vector<unsigned long>::size_type i = (partition_start[iter2] - 1); i != partition_end[iter2]; i++) {
                    switch (toupper(alignment[iter1][i])) {
                        case 'A': counter++; break;
                        case 'C': counter++; break;
                        case 'D': counter++; break;
                        case 'E': counter++; break;
                        case 'F': counter++; break;
                        case 'G': counter++; break;
                        case 'H': counter++; break;
                        case 'I': counter++; break;
                        case 'K': counter++; break;
                        case 'L': counter++; break;
                        case 'M': counter++; break;
                        case 'N': counter++; break;
                        case 'P': counter++; break;
                        case 'Q': counter++; break;
                        case 'R': counter++; break;
                        case 'S': counter++; break;
                        case 'T': counter++; break;
                        case 'V': counter++; break;
                        case 'W': counter++; break;
                        case 'Y': counter++; break;
                        default: break; // In case of other characters
                    }
                }
                // Compute the completeness score for the partition considered
                completeness = counter/(float)(partition_end[iter2] - (partition_start[iter2] - 1));
                // Store the completeness score for the partition considered
                seq_data.push_back(completeness);
            }
            // Store the vector of completeness scores for the sequence considered
            B_matrix.push_back(seq_data);
            // Clear the vector of completeness scores for the sequence considered
            // before we move to the next sequence in the MG-MSA
            seq_data.clear();
        }
    }
} // END OF FUNCTION: B_Matrix_Generator()


// Print_B_Matrix() prints the B-matrix to a file
void Print_B_Matrix(string outname) {
    ofstream outFile;
    
    outFile.open(outname.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with B matrix could not be opened..."  << endl << endl;
        exit(1);
    }
    // Printing results to outFile
    for (vector<string>::size_type i = 0; i != genes.size(); i++) {
        if (i == 0) {
            outFile << ",";
        }
        if (i != (genes.size() - 1)) {
            outFile << genes[i] << ",";
        } else {
            outFile << genes[i] << endl;
        }
    }
    // Printing results to outFile1
    for (vector<vector <float>>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        outFile << taxon[iter1] << ",";
        for (vector<vector<int> >::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
            if (iter2 != (genes.size() - 1)) {
                outFile << fixed << setprecision(4) << B_matrix[iter1][iter2] << ",";
            } else {
                outFile << fixed << setprecision(4) << B_matrix[iter1][iter2] << endl;
            }
        }
    }
    outFile.close();
} // END OF FUNCTION: Print_B_Matrix()


// R_Matrix_Generator() reads alignment, partition_start, and partition_end (all vectors).
// Based on data in these vectors, the function creates a 2D vector of float numbers, with
// each number representing the proportion of partitions that are complete for both taxa x
// and y. The scores are stored in an external variable called R_matrix
void R_Matrix_Generator(string datatype) {
    char seq1('N');           // Expected answer (i.e., no unambiguous character state)
    char seq2('N');           // Expected answer (i.e., no unambiguous character state)
    unsigned long counter(0); // Variable holding the number of unambiguous characters
    float completeness(0.0);  // Completeness score for gene x
    bool empty;               // Boolean variable to indicate that a partition was empty
    vector<float> seq_data;   // 1D container for completeness scores of

    // If datatype is DNA, then proceed
    if (toupper(datatype[0]) == 'D') {
        // For each sequence in the MG-MSA
        for (vector<vector<int> >::size_type iter1 = 0; iter1 != alignment.size(); iter1++) {
            // For each other sequence in the MSG-MSA
            for (vector<vector<int> >::size_type iter2 = 0; iter2 != alignment.size(); iter2++) {
                counter = 0; // Reset counter for every pair of sequences considered
                // For a given partition
                for (vector<vector<int> >::size_type iter3 = 0; iter3 != genes.size(); iter3++) {
                    // For every site in the partition considered
                    empty = true; // Assume that the partition is empty
                    seq1 = 'N';   // Assume expected answer (i.e., no unambiguous character state)
                    seq2 = 'N';   // Assume expected answer (i.e., no unambiguous character state)
                    // For a set of sites within this partition
                    for (vector<unsigned long>::size_type i = partition_start[iter3]; i != partition_end[iter3]; i++) {
                        switch (toupper(alignment[iter1][i])) {
                            case 'A': seq1 = 'Y'; break;
                            case 'C': seq1 = 'Y'; break;
                            case 'G': seq1 = 'Y'; break;
                            case 'T': seq1 = 'Y'; break;
                            case 'U': seq1 = 'Y'; break;
                            default: break; // In case of other characters
                        }
                        switch (toupper(alignment[iter2][i])) {
                            case 'A': seq2 = 'Y'; break;
                            case 'C': seq2 = 'Y'; break;
                            case 'G': seq2 = 'Y'; break;
                            case 'T': seq2 = 'Y'; break;
                            case 'U': seq2 = 'Y'; break;
                            default: break; // In case of other characters
                        }
                        if (seq1 == 'Y' && seq2 == 'Y') {
                            empty = false; // There are homologous sites with unambiguous character states
                        }
                    }
                    if (empty == false) {
                        counter++; // Increments the number of non-empty partitions
                    }
                    empty = true; // Reset assumption that the partition is empty
                    seq1 = 'N';   // Reset the expected answer
                    seq2 = 'N';   // Reset the expected answer
                }
                // Compute the completeness score for the partition considered
                completeness = (float)counter/genes.size();
                // Store the completeness score for the partition considered
                seq_data.push_back(completeness);
            }
            // Store the vector of completeness scores for the pairs of sequences considered
            R_matrix.push_back(seq_data);
            // Clear the vector of completeness scores for the pairs of sequences considered
            // before we move to the next pairs of sequences in the MG-MSA
            seq_data.clear();
        }
    } else { // If datatype is protein, then proceed
        // For each sequence in the MG-MSA
        for (vector<vector<int> >::size_type iter1 = 0; iter1 != alignment.size(); iter1++) {
            // For each partition in this sequence
            for (vector<vector<int> >::size_type iter2 = 0; iter2 != alignment.size(); iter2++) {
                counter = 0; // reset counter for every pair of sequences considered
                // For every site in the partition considered
                empty = true; // Assume that the partition is empty
                seq1 = 'N';   // Assume expected answer (i.e., no unambiguous character state)
                seq2 = 'N';   // Assume expected answer (i.e., no unambiguous character state)
                // For a given partition
                for (vector<vector<int> >::size_type iter3 = 0; iter3 != genes.size(); iter3++) {
                    // For a set of sites within this partition
                    for (vector<unsigned long>::size_type i = partition_start[iter3]; i != partition_end[iter3]; i++) {
                        switch (toupper(alignment[iter1][i])) {
                            case 'A': seq1 = 'Y'; break;
                            case 'C': seq1 = 'Y'; break;
                            case 'D': seq1 = 'Y'; break;
                            case 'E': seq1 = 'Y'; break;
                            case 'F': seq1 = 'Y'; break;
                            case 'G': seq1 = 'Y'; break;
                            case 'H': seq1 = 'Y'; break;
                            case 'I': seq1 = 'Y'; break;
                            case 'K': seq1 = 'Y'; break;
                            case 'L': seq1 = 'Y'; break;
                            case 'M': seq1 = 'Y'; break;
                            case 'N': seq1 = 'Y'; break;
                            case 'P': seq1 = 'Y'; break;
                            case 'Q': seq1 = 'Y'; break;
                            case 'R': seq1 = 'Y'; break;
                            case 'S': seq1 = 'Y'; break;
                            case 'T': seq1 = 'Y'; break;
                            case 'V': seq1 = 'Y'; break;
                            case 'W': seq1 = 'Y'; break;
                            case 'Y': seq1 = 'Y'; break;
                            default: break; // In case of other characters
                        }
                        switch (toupper(alignment[iter2][i])) {
                            case 'A': seq2 = 'Y'; break;
                            case 'C': seq2 = 'Y'; break;
                            case 'D': seq2 = 'Y'; break;
                            case 'E': seq2 = 'Y'; break;
                            case 'F': seq2 = 'Y'; break;
                            case 'G': seq2 = 'Y'; break;
                            case 'H': seq2 = 'Y'; break;
                            case 'I': seq2 = 'Y'; break;
                            case 'K': seq2 = 'Y'; break;
                            case 'L': seq2 = 'Y'; break;
                            case 'M': seq2 = 'Y'; break;
                            case 'N': seq2 = 'Y'; break;
                            case 'P': seq2 = 'Y'; break;
                            case 'Q': seq2 = 'Y'; break;
                            case 'R': seq2 = 'Y'; break;
                            case 'S': seq2 = 'Y'; break;
                            case 'T': seq2 = 'Y'; break;
                            case 'V': seq2 = 'Y'; break;
                            case 'W': seq2 = 'Y'; break;
                            case 'Y': seq2 = 'Y'; break;
                            default: break; // In case of other characters
                        }
                        if (seq1 == 'Y' && seq2 == 'Y') {
                            empty = false; // Register that a partition is not empty
                        }
                    }
                    if (empty == false) {
                        counter++;
                    }
                    empty = true; // Reset assumption that the partition is empty
                    seq1 = 'N';   // Reset the expected answer
                    seq2 = 'N';   // Reset the expected answer
                }
                // Compute the completeness score for the partition considered
                completeness = (float)counter/genes.size();
                // Store the completeness score for the partition considered
                seq_data.push_back(completeness);
            }
            // Store the vector of completeness scores for the pairs of sequences considered
            R_matrix.push_back(seq_data);
            // Clear the vector of completeness scores for the pairs of sequences considered
            // before we move to the next pairs of sequences in the MG-MSA
            seq_data.clear();
        }
    }
} // END OF FUNCTION: R_Matrix_Generator()


// Print_R_Matrix() prints the R-matrix to a file
void Print_R_Matrix(string outname) {
    ofstream outFile;
    
    outFile.open(outname.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with R matrix could not be opened..."  << endl << endl;
        exit(1);
    }
    // Printing results to outFile
    for (vector<string>::size_type i = 0; i != taxon.size(); i++) {
        if (i == 0) {
            outFile << ",";
        }
        if (i != (taxon.size() - 1)) {
            outFile << taxon[i] << ",";
        } else {
            outFile << taxon[i] << endl;
        }
    }
    // Printing results to outFile???
    for (vector<vector <float>>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        outFile << taxon[iter1] << ",";
        for (vector<vector<int> >::size_type iter2 = 0; iter2 != taxon.size(); iter2++) {
            if (iter2 != (taxon.size() - 1)) {
                outFile << fixed << setprecision(4) << R_matrix[iter1][iter2] << ",";
            } else {
                outFile << fixed << setprecision(4) << R_matrix[iter1][iter2] << endl;
            }
        }
    }
    outFile.close();
} // END OF FUNCTION: Print_R_Matrix()


// Print_qh_Vector() prints the q_h vector to a file
void Print_qh_Vector(string outName) {
    float sum;        // Variable to hold the sum over all taxa for a partition
    float average;    // Variable holding the everage for a partition
    ofstream outFile;
    
    outFile.open(outName.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with q_h vector could not be opened..."  << endl << endl;
        exit(1);
    }
    outFile << "Gene," << "qh_value" << endl;
    for (vector<string>::size_type iter1 = 0; iter1 != genes.size(); iter1++) {
        sum = 0.0;
        for (vector<string>::size_type iter2 = 0; iter2 != taxon.size(); iter2++) {
            sum = sum + B_matrix[iter2][iter1];
        }
        average = sum/taxon.size();
        outFile << genes[iter1] << "," << fixed << setprecision(4) << average << endl;
    }
    outFile.close();
} // END OF FUNCTION: Print_qh_Vector()


// Print_pi_Vector() prints the p_i vector to a file
void Print_pi_Vector(string outName) {
    float sum;        // Variable to hold the sum over all partitions for a taxon
    float average;    // Variable holding the everage for a taxon
    ofstream outFile;
    
    outFile.open(outName.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with p_i vector could not be opened..."  << endl << endl;
        exit(1);
    }
    outFile << "Taxon," << "pi_value" << endl;
    for (vector<string>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        sum = 0.0;
        for (vector<string>::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
            sum = sum + B_matrix[iter1][iter2];
        }
        average = sum/genes.size();
        outFile << taxon[iter1] << "," << fixed << setprecision(4) << average << endl;
    }
    outFile.close();
} // END OF FUNCTION: Print_pi_Vector()


// Print_Histogram_qh() prints an R script to produce a histogram of q_h values
void Print_Histogram_qh(string outName1, string outName2, string outName3) {
    ofstream outFile;
    
    outFile.open(outName1.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with R script for generating" << endl;
        cerr << "       histogram of q_h could not be opened..."  << endl << endl;
        exit(1);
    }
    outFile << "d <- read.csv(\"" << outName2 << "\", header=T)" << endl;
    outFile << "head(d)" << endl;
    outFile << "pdf(height=4, width=3.5, file=\"" << outName3 << "\")" << endl;
    outFile << "cbks <- seq(0,1,0.025)" << endl;
    outFile << "hist(d$qh_value, breaks = cbks, col=\"lightblue\", freq = TRUE, xlim=c(0,1), xlab=\"qh\", main=\"Distribution of qh\")" << endl;
    outFile << "dev.off()" << endl;
    outFile.close();
} // END OF FUNCTION: Print_Histogram_qh()


// Print_Histogram_pi() prints an R script to produce a histogram of p_i values
void Print_Histogram_pi(string outName1, string outName2, string outName3) {
    ofstream outFile;
    
    outFile.open(outName1.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with R script for generating" << endl;
        cerr << "       histogram of p_i could not be opened..."  << endl << endl;
        exit(1);
    }
    outFile << "d <- read.csv(\"" << outName2 << "\", header=T)" << endl;
    outFile << "head(d)" << endl;
    outFile << "pdf(height=4, width=3.5, file=\"" << outName3 << "\")" << endl;
    outFile << "cbks <- seq(0,1,0.025)" << endl;
    outFile << "hist(d$pi_value, breaks = cbks, col=\"lightblue\", freq = TRUE, xlim=c(0,1), xlab=\"pi\", main=\"Distribution of pi\")" << endl;
    outFile << "dev.off()" << endl;
    outFile.close();
} // END OF FUNCTION: Print_Histogram_pi()


// Print_Heat_Map_B() prints information content in B-matrix into a heat map
void Print_Heat_Map_B(string outname) {
    const int cell(5);            // Height and width of a cell in heat map
    const int spacer(5);          // Space between name and cells in heat map
    const int margin(3);          // Margin between edge and content
    const int offset(4);          // Aligns text with cells
//    const int height(9);          // Offset along the Y axis
//    const int width(3);           // Offset along the X axis
    unsigned int enlarge(0);      // Used to enlarge colour code
    const float scale(3.0);       // Scale is a factor that works with nameLength
    unsigned long legend_width;   // Width of the box with colour code
    unsigned long image_width;    // Full width of image
    unsigned long full_height;    // Full height of image
    unsigned long nameLength(0);  // Variable holding the number of letters in longest taxon name
    unsigned long geneLength(0);  // Variable holding the number of letters in longest gene name
    unsigned long textLength(10); // Length of text in box with colour code
    string name;                  // Temporary string needed to hold variables
    ofstream outFile;             // File with heatmap (in .svg file format)

    outFile.open(outname.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with rectangular heat map could not be opened..."  << endl << endl;
        exit(1);
    }

    // CALCULATE DIMENSIONS NEEDED TO CREATE IMAGE
    // 1. Length of longest sequence name
    for (vector<string>::size_type i = 0; i != taxon.size(); i++) {
        name = taxon[i];
        if (name.size() > nameLength) {
            nameLength = name.size();
        }
    }
    // 2. Length of longest gene name
    for (vector<string>::size_type i = 0; i != genes.size(); i++) {
        name = genes[i];
        if (name.size() > geneLength) {
            geneLength = name.size();
        }
    }
    // 3. Width of box with colour code
    // Scaling the size of colour code at the top right corner of the heat map
    if (taxon.size() < 22) {
        enlarge = 1; // Normal size
    } else {
        enlarge = 2; // Enlarged size
    }
    legend_width = spacer + (enlarge * cell) + (enlarge * margin) + (scale * textLength) + margin;

    // 4. Width of image without colour code
    image_width = margin + (scale * nameLength) + spacer + (cell * genes.size());
        
    // 5. Height of whole image
    full_height = margin +(scale * geneLength) + spacer + (cell * taxon.size()) + margin;
    
    // Safeguarding the height so that an MSA with few sequences does not look odd
    if (full_height < (margin + (scale * geneLength) + spacer + (11 * 2 * cell) + margin)) {
        full_height = margin + (scale * geneLength) + spacer + (11 * 2 * cell) + margin;
    }

    // Note on 4 and 5 (above)
    // margin refers to the distance between the edge and the image's content
    // 3 * nameLength is the space occupied by taxon names
    // 3 * geneLength is the space needed for gene names
    // spacer is the space needed between taxon names and heat map
    // cell is space needed for each unit square in the heat map

    // PASS INFORMATION AND RESULTS TO svg FILE
    outFile << "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"no\"?>" << endl;
    outFile << "<!-- created by RawIC version " << VERSION << " -->" << endl;
    outFile << "<svg" << endl;
    outFile << "\txmlns:svg=\"http://www.w3.org/2000/svg\"" << endl;
    outFile << "\txmlns=\"http://www.w3.org/2000/svg\"" << endl;
    outFile << "\tversion=\"1.0\"" << endl;
    outFile << "\twidth=\"" << image_width + legend_width << "\"" << endl; // full width of the heat map
    outFile << "\theight=\"" << full_height << "\"" << endl;               // full height of the heat map
    outFile << "\tid=\"svg2\">" << endl;
    outFile << "\t<defs id=\"defs4\" />" << endl;
    
    // 6. Distribute taxon names along the left site of the heat map
    for (vector<string>::size_type i = 0; i != taxon.size(); i++) {
        name = taxon[i];
        outFile << "<text" << endl;
        outFile << "\tx=\"" << margin + (scale * nameLength) << "\"" << endl;
        outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (5 * i) + offset << "\"" << endl;
        outFile << "\tfont-family=\"monospace\"" << endl;
        outFile << "\tfont-size=\"" << 5 << "\"" << endl;
        outFile << "\ttext-anchor=\"end\"" << endl;
        outFile << ">" << name << "</text>" << endl;
    }
    
    // 7. Distribute gene names along the upper site of the heat map
    for (vector<string>::size_type i = 0; i != genes.size(); i++) {
        name = genes[i];
        outFile << "<text" << endl;
        outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * i) + offset << "\"" << endl;
        outFile << "\ty=\"" << margin + (scale * geneLength) << "\"" << endl;
        outFile << "\tfont-family=\"monospace\"" << endl;
        outFile << "\tfont-size=\"" << 5 << "\"" << endl;
        outFile << "\ttext-anchor=\"start\"" << endl;
        outFile << "\ttransform=\"rotate(-90," << margin + (scale * nameLength) + spacer + (5 * i) + offset << "," << (scale * geneLength) + margin << ")\"" << endl;
        outFile << ">" << name << "</text>" << endl;
    }
    
    // 8. Distribute colour-coded cells
    for (vector<string>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        for (vector<string>::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
            if (B_matrix[iter1][iter2] <= 1 && B_matrix[iter1][iter2] > 0.9) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#FFFFFF;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.9 && B_matrix[iter1][iter2] > 0.8) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#F7FBFF;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.8 && B_matrix[iter1][iter2] > 0.7) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#DEEBF7;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.7 && B_matrix[iter1][iter2] > 0.6) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#C6DBEF;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.6 && B_matrix[iter1][iter2] > 0.5) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#9ECAE1;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.5 && B_matrix[iter1][iter2] > 0.4) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#6BAED6;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.4 && B_matrix[iter1][iter2] > 0.3) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#4292C6;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.3 && B_matrix[iter1][iter2] > 0.2) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#2171B5;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.2 && B_matrix[iter1][iter2] > 0.1) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#08519C;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] <= 0.1 && B_matrix[iter1][iter2] > 0.0) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#08306B;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (B_matrix[iter1][iter2] == 0.0) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + spacer + (5 * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (5 * iter1) + (scale * geneLength) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#EF3B2C;stroke-width:0.1;stroke:black\" />" << endl;
            }
        }
    }
    
    // 9. Print colour code on the right of heat map
    // 9.1 Values in the range [1.0, 0.9[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 0) << "\"" << endl;
    outFile << "\tstyle=\"fill:#FFFFFF;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 0) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.9 </text>" << endl;
    
    // 9.2 Values in the range [0.9, 0.8[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 1) << "\"" << endl;
    outFile << "\tstyle=\"fill:#F7FBFF;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 1) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.8 </text>" << endl;

    // 9.3 Values in the range [0.8, 0.7[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 2) << "\"" << endl;
    outFile << "\tstyle=\"fill:#DEEBF7;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 2) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.7 </text>" << endl;

    // 9.4 Values in the range [0.7, 0.6[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 3) << "\"" << endl;
    outFile << "\tstyle=\"fill:#C6DBEF;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 3) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.6 </text>" << endl;

    // 9.4 Values in the range [0.6, 0.5[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 4) << "\"" << endl;
    outFile << "\tstyle=\"fill:#9ECAE1;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 4) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.5 </text>" << endl;

    // 9.5 Values in the range [0.5, 0.4[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 5) << "\"" << endl;
    outFile << "\tstyle=\"fill:#6BAED6;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 5) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.4 </text>" << endl;

    // 9.6 Values in the range [0.4, 0.3[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 6) << "\"" << endl;
    outFile << "\tstyle=\"fill:#4292C6;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 6) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.3 </text>" << endl;

    // 9.7 Values in the range [0.3, 0.2[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 7) << "\"" << endl;
    outFile << "\tstyle=\"fill:#2171B5;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 7) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.2 </text>" << endl;

    // 9.8 Values in the range [0.2, 0.1[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 8) << "\"" << endl;
    outFile << "\tstyle=\"fill:#08519C;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 8) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.1 </text>" << endl;

    // 9.9 Values in the range [0.1, 0.0[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 9) << "\"" << endl;
    outFile << "\tstyle=\"fill:#08306B;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 9) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.0 </text>" << endl;
  
    // 9.10 Values equal to 0.0
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 10) << "\"" << endl;
    outFile << "\tstyle=\"fill:#EF3B2C;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << image_width + (2 * spacer) + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << margin + (scale * geneLength) + spacer + (enlarge * cell * 10) + (enlarge * offset + (enlarge/2.0)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">= 0.0 </text>" << endl;
    outFile << "</svg>" << endl;
    outFile.close();
} // END OF FUNCTION: Print_Heat_Map_B()


// Print_Heat_Map_R() prints information content in R-matrix into a triangulat heat map
void Print_Heat_Map_R(string outname) {
    const int cell(5);            // Height and width of a cell in heat map
    const int spacer(5);          // Space between name and cells in heat map
    const int margin(3);          // Margin between edge and content
    const int height(9);          // Offset along the Y axis
    const int width(3);           // Offset along the X axis
    unsigned int enlarge(0);      // Used to enlarge colour code
    const float scale(2.25);      // Scale is a factor that works with nameLength
    unsigned long full_width;     // Full width of image
    unsigned long full_height;    // Full height of image
    unsigned long nameLength(0);  // Variable holding the number of letters in longest taxon name
    string name;                  // Temporary string needed to hold variables
    ofstream outFile;             // File with heatmap (in .svg file format)

    outFile.open(outname.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with triangular heat map could not be opened..."  << endl << endl;
        exit(1);
    }

    // CALCULATE DIMENSIONS NEEDED TO CREATE IMAGE
    // 1. Length of longest sequence name
    for (vector<string>::size_type i = 0; i != taxon.size(); i++) {
        name = taxon[i];
        if (name.size() > nameLength) {
            nameLength = name.size();
        }
    }
    // 2. Width of whole image
    full_width = margin + (scale * nameLength) + (cell * taxon.size()) + margin;
    
    // 3. Height of whole image
    full_height = full_width; // The teat map should be a square
    
    // Note on 2 and 3 (above)
    // The heat map should be a trangle on a square. In this regard,
    // margin refers to the distance between the edge of the square and the content
    // 3 * nameLength is the space required by the taxon names
    // spacer is the space needed between taxon names and heat map
    // cell is space needed for each unit square in the heat map

    // Safeguarding the height so that an MSA with few sequences does not look odd
    if (full_height < (margin + spacer + (11 * 2 * cell) + margin)) {
        full_height = margin + spacer + (11 * 2 * cell) + margin;
        full_width = full_height;
    }

    // PASS INFORMATION AND RESULTS TO svg FILE
    // 4. Set up the output file to be recognised as an SVG file
    outFile << "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"no\"?>" << endl;
    outFile << "<!-- created by RawIC version " << VERSION << " -->" << endl;
    outFile << "<svg" << endl;
    outFile << "\txmlns:svg=\"http://www.w3.org/2000/svg\"" << endl;
    outFile << "\txmlns=\"http://www.w3.org/2000/svg\"" << endl;
    outFile << "\tversion=\"1.0\"" << endl;
    outFile << "\twidth=\"" << full_width << "\"" << endl; // full width of the heat map
    outFile << "\theight=\"" << full_height << "\"" << endl; // full height of the heat map
    outFile << "\tid=\"svg2\">" << endl;
    outFile << "\t<defs id=\"defs4\" />" << endl;
    
    // 5. Distribute taxon names along the left site of the heat map
    for (vector<string>::size_type i = 0; i != taxon.size(); i++) {
        name = taxon[i];
        outFile << "<text" << endl;
        outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * i + width) << "\"" << endl;
        outFile << "\ty=\"" << margin + (cell * i + height) << "\"" << endl;
        outFile << "\tfont-family=\"monospace\"" << endl;
        outFile << "\tfont-size=\"" << 5 << "\"" << endl;
        outFile << "\ttext-anchor=\"end\"" << endl;
        outFile << "\ttransform=\"rotate(-45," << margin + (scale * nameLength) + (cell * i + width) << "," << margin + (cell * i + height) << ")\"" << endl;
        outFile << ">" << name << "</text>" << endl;
    }

    // 6. Distribute colour-coded cells
    for (vector<string>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        for (vector<string>::size_type iter2 = iter1 + 1 ; iter2 != taxon.size(); iter2++) {
            if (R_matrix[iter1][iter2] <= 1 && R_matrix[iter1][iter2] > 0.9) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#FFFFFF;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.9 && R_matrix[iter1][iter2] > 0.8) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#F7FBFF;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.8 && R_matrix[iter1][iter2] > 0.7) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#DEEBF7;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.7 && R_matrix[iter1][iter2] > 0.6) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#C6DBEF;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.6 && R_matrix[iter1][iter2] > 0.5) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#9ECAE1;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.5 && R_matrix[iter1][iter2] > 0.4) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#6BAED6;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.4 && R_matrix[iter1][iter2] > 0.3) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#4292C6;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.3 && R_matrix[iter1][iter2] > 0.2) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#2171B5;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.2 && R_matrix[iter1][iter2] > 0.1) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#08519C;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] <= 0.1 && R_matrix[iter1][iter2] > 0.0) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#08306B;stroke-width:0.1;stroke:black\" />" << endl;
            }
            if (R_matrix[iter1][iter2] == 0.0) {
                outFile << "<rect" << endl;
                outFile << "\twidth=\"" << cell << "\"" << endl;
                outFile << "\theight=\"" << cell << "\"" << endl;
                outFile << "\tx=\"" << margin + (scale * nameLength) + (cell * iter2) << "\"" << endl;
                outFile << "\ty=\"" << margin + (cell * iter1) + spacer << "\"" << endl;
                outFile << "\tstyle=\"fill:#EF3B2C;stroke-width:0.1;stroke:black\" />" << endl;
            }
        }
    }

    // 7. Print colour code on the lower left of heat map
    // Scaling the size of colour code at the bottom left corner of the heat map
    if (taxon.size() < 30) {
        enlarge = 1; // Normal size
    } else {
        enlarge = 2; // Enlarged size
    }

    // 7.1 Values in the range [1.0, 0.9[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (11 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#FFFFFF;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (10 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.9 </text>" << endl;
    
    // 9.2 Values in the range [0.9, 0.8[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (10 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#F7FBFF;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (9 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.8 </text>" << endl;

    // 9.3 Values in the range [0.8, 0.7[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (9 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#DEEBF7;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (8 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.7 </text>" << endl;

    // 9.4 Values in the range [0.7, 0.6[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (8 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#C6DBEF;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (7 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.6 </text>" << endl;

    // 9.4 Values in the range [0.6, 0.5[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (7 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#9ECAE1;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (6 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.5 </text>" << endl;

    // 9.5 Values in the range [0.5, 0.4[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (6 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#6BAED6;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (5 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.4 </text>" << endl;

    // 9.6 Values in the range [0.4, 0.3[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (5 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#4292C6;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (4 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.3 </text>" << endl;

    // 9.7 Values in the range [0.3, 0.2[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (4 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#2171B5;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (3 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.2 </text>" << endl;

    // 9.8 Values in the range [0.2, 0.1[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (3 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#08519C;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (2 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.1 </text>" << endl;

    // 9.9 Values in the range [0.1, 0.0[
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (2 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#08306B;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (1 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">> 0.0 </text>" << endl;
  
    // 9.10 Values equal to 0.0
    outFile << "<rect" << endl;
    outFile << "\twidth=\"" << enlarge * cell << "\"" << endl;
    outFile << "\theight=\"" << enlarge * cell << "\"" << endl;
    outFile << "\tx=\"" << margin << "\"" << endl;
    outFile << "\ty=\"" << full_height - (margin + (1 * enlarge * cell)) << "\"" << endl;
    outFile << "\tstyle=\"fill:#EF3B2C;stroke-width:0.1;stroke:black\" />" << endl;

    outFile << "<text" << endl;
    outFile << "\tx=\"" << margin + (enlarge * cell) + (enlarge * margin) << "\"" << endl;
    outFile << "\ty=\"" << full_height - (1 + margin + (0 * enlarge * cell)) << "\"" << endl;
    outFile << "\tfont-family=\"Arial\"" << endl;
    outFile << "\tfont-size=\"" << enlarge * 5 << "\"" << endl;
    outFile << "\ttext-anchor=\"start\"" << endl;
    outFile << ">= 0.0 </text>" << endl;
    outFile << "</svg>" << endl;
    outFile.close();
} // END OF FUNCTION: Print_Heat_Map_R()


// MAIN PROGRAM
int main(int argc, const char * argv[]) {
    // DECLARATION OF VARIABLES
    unsigned long columns(0);     // Variable holding the number of columns in the MSA
    float sum(0.0);               // Variable holding the sum of b'_ij values
    float average;                // Vatiable holding the average
    float min_bhi(1.0);           // Minimum observed value of b'_hi
    float max_bhi(0.0);           // Maximum observed value of b'_hi
    float min_qh(1.0);            // Minimum observed value of q_h
    float max_qh(0.0);            // Maximum observed value of q_h
    float min_pi(1.0);            // Minimum observed value of p_i
    float max_pi(0.0);            // Maximum observed value of p_i
    float min_rij(1.0);           // Minimum observed value of r_ij
    float max_rij(0.0);           // Maximum observed value of r_ij
    string sequence("");          // String holding a temporary sequence
    string name("");              // String holding a temporary sequence name
    string msaFileName;           // String with name of input file with multi-gene MSA
    string partFileName;          // String with name of input file with gene partitions
    string dataType;              // Variable with type of data
    string outName1;              // String with name of 1st outfile - B matrix
    string outName2;              // String with name of 2nd outfile - q_j vector
    string outName3;              // String with name of 3rd outfile - p_i vector
    string outName4;              // String with name of 4nd outfile - R matrix
    string outName5;              // String with name of 5th outfile - histogram_q_j (R script)
    string outName6;              // String with name of 7th outfile - histogram_p_i (R script)
    string outName7;              // String with name of 6th outfile - hidtogram_q_j (PDF file)
    string outName8;              // String with name of 8th outfile - hidtogram_p_i (PDF file)
    string outName9;              // String with name of 9th outfile - summary statistics
    string outName10;             // String with name of 10th outfile - heat map of b'_ij (SVG file)
    string outName11;             // String with name of 11th outfile - heat map of r_ij (SVG file)
    ifstream inFile1;             // File with the FASTA-formatted multi-gene MSA
    ifstream inFile2;             // File with matching partitions for the MG-MSA
    ofstream outFile;             // File with Minimum Reporting Standard (in .txt file format)


    if (argc != 4) {
        cerr << "\nSoftware  : RawIC v" << fixed << setprecision(1) << VERSION << endl;
        cerr << "Copyright : 2026, Lars Jermiin" << endl;
        cerr << "Contact   : lars.jermiin [at] universityofgalway.ie / anu.edu.au" << endl << endl;
        cerr << "Error     : Invalid syntax and/or invalid options used" << endl;
        cerr << "Syntax    : rawic <infile1> <infile2> <D|P>" << endl;
        cerr << "Options   : See below ..." << endl << endl;
        cerr << "  infile1   Text file with FASTA-formatted multi-gene MSA" << endl;
        cerr << "  infile2   Text file with partitions for these data" << endl;
        cerr << "    D|P     DNA or Protein" << endl << endl;
        exit(1);
    }
    msaFileName = argv[1];
    partFileName = argv[2];
    dataType = argv[3];
    
    // 1 - CHECKING WHETHER INPUT CONFORMS TO EXPECTATIONS
    // Check availability of first input file
    inFile1.open(msaFileName.c_str());
    if (!inFile1) {
        cerr << "\nERROR: File with the FASTA-formatted multi-gene MSA not found..."  << endl << endl;
        exit(1);
    }
    // We now know that inFile1 can be opened, so we will close it until it is needed
    inFile1.close();
    // Check availability of second input file
    inFile2.open(partFileName.c_str());
    if (!inFile2) {
        cerr << "\nERROR: File with matching partitions for the MG-MSA not found..."  << endl << endl;
        exit(1);
    }
    // We now know that inFile2 can be opened, so we will close it until it is needed
    inFile2.close();
    // Check choice of data
    if (toupper(dataType[0]) != 'D' && toupper(dataType[0]) != 'P') {
        cerr << "\nERROR: Incorrect choice of data type: [D|P]\n"  << endl << endl;
        exit(1);
    }

    // 2 - PREPARE NAMES OF OUTPUT FILES
    outName1.clear();
    for (string::size_type i = 0; i != msaFileName.size() && msaFileName[i] != '.'; ++i) {
        outName1 += msaFileName[i];
    }
    // Prepare names of all output files
    outName11 = outName1 + "_heat-map_R.svg";
    outName10 = outName1 + "_heat-map_B.svg";
    outName9 = outName1 + "_MG-MRS.txt";
    outName8 = outName1 + "_histogram_pi.pdf";
    outName7 = outName1 + "_histogram_qh.pdf";
    outName6 = outName1 + "_histogram_pi.R";
    outName5 = outName1 + "_histogram_qh.R";
    outName4 = outName1 + "_R-matrix.csv";
    outName3 = outName1 + "_pi-vector.csv";
    outName2 = outName1 + "_qh-vector.csv";
    outName1 = outName1 + "_B-matrix.csv";
    
    // 3 - READ FIRST INPUT FILE (text file with FASTA-formatted MG-MSA)
    Read_Fasta_File(msaFileName);
    // Loop checks whether any sequence names are missing
    for (vector<string>::size_type i = 0; i != taxon.size(); i++) {
        name = taxon[i];  // Assigns taxon[i] to name
        if (name.size() == 0) {
            // Report an error message if a sequence name is missing
            cerr << "\nERROR: Name of sequence " << i+1 << " missing." << endl;
            cerr << "       Check the alignment file."  << endl << endl;
            exit(1);
        }
    }
    // Loop checks whether any sequence differ in length
    for (vector<string>::size_type i = 0; i != alignment.size(); i++) {
        if (i == 0) {
            sequence = alignment[i];   // Assigns alignment[0] to sequence
            columns = sequence.size(); // Determins the length of alignment[0]
        } else {
            sequence = alignment[i];   // Assigns alignment[i] to a sequence
            // Report an error message if the sequences have different lengths
            if (columns != sequence.size()) {
                cerr << "\nERROR: Length of sequence " << i+1 << "differs from" << endl;
                cerr << "       that of sequence 1. Check the alignment file."  << endl << endl;
                exit(1);
            }
        }
    }

    // 4 - READ SECOND INPUT FILE (TEXT file with the partitions for the MG-MSA)
    Read_Partition_File(partFileName);
        
    // 5 - GENERATE MATRIX WITH b'_ij VALUES (for each partition in each sequence)
    B_Matrix_Generator(dataType);
    
    // 6 - GENERATE MATRIX WITH r_ij VALUES (for all pairs of sequences)
    R_Matrix_Generator(dataType);
    
    // 7 - PREPARING MULTIPLE TYPES OF OUTPUT
    // 7.1 - Print the B-matrix to file
    Print_B_Matrix(outName1);

    // 7.2 - Find min and max values of b'_ij
    min_bhi = 1.0;
    max_bhi = 0.0;
    for (vector<string>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        for (vector<string>::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
            if (B_matrix[iter1][iter2] < min_bhi) {
                min_bhi = B_matrix[iter1][iter2];
            }
            if (B_matrix[iter1][iter2] > max_bhi) {
                max_bhi = B_matrix[iter1][iter2];
            }
        }
    }

    // 7.3 - Print the q_j vector to file
    Print_qh_Vector(outName2);
    
    // 7.4 - Find min and max values of q_j
    min_qh = 1.0;
    max_qh = 0.0;
    for (vector<string>::size_type iter1 = 0; iter1 != genes.size(); iter1++) {
        sum = 0.0;
        for (vector<string>::size_type iter2 = 0; iter2 != taxon.size(); iter2++) {
            sum = sum + B_matrix[iter2][iter1];
        }
        average = sum/taxon.size();
        if (average < min_qh) {
            min_qh = average;
        }
        if (average > max_qh) {
            max_qh = average;
        }
    }
        
    // 7.5 - Print the p_i vector to file
    Print_pi_Vector(outName3);
    
    // 7.6 - Find min and max values of p_i
    min_pi = 1.0;
    max_pi = 0.0;
    for (vector<string>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        sum = 0.0;
        for (vector<string>::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
            sum = sum + B_matrix[iter1][iter2];
        }
        average = sum/genes.size();
        if (average < min_pi) {
            min_pi = average;
        }
        if (average > max_pi) {
            max_pi = average;
        }
    }

    // 7.7 Print R matrix to file
    Print_R_Matrix(outName4);
    
    // 7.8 - Find min and max values of r_ij
    min_rij = 1.0;
    max_rij = 0.0;
    for (vector<string>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        for (vector<string>::size_type iter2 = 0; iter2 != taxon.size(); iter2++) {
            if (R_matrix[iter1][iter2] < min_rij) {
                min_rij = R_matrix[iter1][iter2];
            }
            if (R_matrix[iter1][iter2] > max_rij) {
                max_rij = R_matrix[iter1][iter2];
            }
        }
    }
    
    // 7.9 - Print R script for producing histogram of q_h values
    Print_Histogram_qh(outName5, outName2, outName7);
    
    // 7.10 - Print R script for producing histogram of p_i values
    Print_Histogram_pi(outName6, outName3, outName8);

    // 7.11 - Print MRS to terminal and file
    outFile.open(outName9.c_str());
    if (!outFile) {
        cerr << "\nERROR: Output file with MRS could not be opened..."  << endl << endl;
        exit(1);
    }
    cout << "\n--------------------------------------------------------" << endl;
    outFile << "\n--------------------------------------------------------" << endl;
    cout << "          Summary Statistics from Analysis" << endl;
    outFile << "          Summary Statistics from Analysis" << endl;
    cout << "--------------------------------------------------------" << endl;
    outFile << "--------------------------------------------------------" << endl;
    cout << "Software .................................. RawIC" << endl;
    outFile << "Software .................................. RawIC" << endl;
    cout << "Version ................................... " << fixed << setprecision(2) << VERSION << endl;
    outFile << "Version ................................... " << fixed << setprecision(2) << VERSION << endl;
    if (toupper(dataType[0]) == 'D') {
        cout << "Alphabet .................................. Nucleotides" << endl;
        outFile << "Alphabet .................................. Nucleotides" << endl;
    } else {
        cout << "Alphabet .................................. Amino acids" << endl;
        outFile << "Alphabet .................................. Amino acids" << endl;
    }
    cout << "Sequences (m) ............................. " << taxon.size() << endl;
    outFile << "Sequences (m) ............................. " << taxon.size() << endl;
    cout << "Partitions (k) ............................ " << genes.size() << endl;
    outFile << "Partitions (k) ............................ " << genes.size() << endl;
    cout << "Sites (n) ................................. " << columns << endl;
    outFile << "Sites (n) ................................. " << columns << endl;
    sum = 0;
    for (vector<vector <float>>::size_type iter1 = 0; iter1 != taxon.size(); iter1++) {
        for (vector<vector<int> >::size_type iter2 = 0; iter2 != genes.size(); iter2++) {
            if (B_matrix[iter1][iter2] > 0) {
                sum++;
            }
        }
    }
    average = (float)sum/(taxon.size() * genes.size());
    cout << "b'_hi (min) ............................... " << fixed << setprecision(4) << min_bhi << endl;
    outFile << "b'_hi (min) ............................... " << fixed << setprecision(4) << min_bhi << endl;
    cout << "b'_hi (max) ............................... " << fixed << setprecision(4) << max_bhi << endl;
    outFile << "b'_hi (max) ............................... " << fixed << setprecision(4) << max_bhi << endl;
    cout << "q_h (min) ................................. " << fixed << setprecision(4) << min_qh << endl;
    outFile << "q_h (min) ................................. " << fixed << setprecision(4) << min_qh << endl;
    cout << "q_h (max) ................................. " << fixed << setprecision(4) << max_qh << endl;
    outFile << "q_h (max) ................................. " << fixed << setprecision(4) << max_qh << endl;
    cout << "p_i (min) ................................. " << fixed << setprecision(4) << min_pi << endl;
    outFile << "p_i (min) ................................. " << fixed << setprecision(4) << min_pi << endl;
    cout << "p_i (max) ................................. " << fixed << setprecision(4) << max_pi << endl;
    outFile << "p_i (max) ................................. " << fixed << setprecision(4) << max_pi << endl;
    cout << "P ......................................... " << fixed << setprecision(4) << average << endl;
    outFile << "P ......................................... " << fixed << setprecision(4) << average << endl;
    cout << "r_ij (min) ................................ " << fixed << setprecision(4) << min_rij << endl;
    outFile << "r_ij (min) ................................ " << fixed << setprecision(4) << min_rij << endl;
    cout << "r_ij (max) ................................ " << fixed << setprecision(4) << max_rij << endl;
    outFile << "r_ij (max) ................................ " << fixed << setprecision(4) << max_rij << endl;
    cout << "--------------------------------------------------------" << endl;
    outFile << "--------------------------------------------------------" << endl;
    cout << "Table with b'_hi values (B matrix) ........ " << outName1 << endl;
    outFile << "Table with b'_hi values (B matrix) ........ " << outName1 << endl;
    cout << "Table with q_h values (q_h vector) ........ " << outName2 << endl;
    outFile << "Table with q_h values (q_h vector) ........ " << outName2 << endl;
    cout << "Table with p_i values (p_i vector) ........ " << outName3 << endl;
    outFile << "Table with p_i values (p_i vector) ........ " << outName3 << endl;
    cout << "Table with r_ij values (R matrix) ......... " << outName4 << endl;
    outFile << "Table with r_ij values (R matrix) .........  " << outName4 << endl;
    cout << "R script for making a histogram of q_h .... " << outName5 << endl;
    outFile << "R script for making a histogram of q_h .... " << outName5 << endl;
    cout << "R script for making a histogram of p_i .... " << outName6 << endl;
    outFile << "R script for making a histogram of p_i .... " << outName6 << endl;
    cout << "Text with multi-gene MRS .................. " << outName9 << endl;
    outFile << "Text with multi-gene MRS .................. " << outName9 << endl;
    cout << "SVG file with heat map of B matrix ........ " << outName10 << endl;
    outFile << "SVG file with heat map of B matrix ........ " << outName10 << endl;
    cout << "SVG file with heat map of R matrix ........ " << outName11 << endl;
    outFile << "SVG file with heat map of R matrix ........ " << outName11 << endl;
    cout << "--------------------------------------------------------" << endl;
    outFile << "--------------------------------------------------------" << endl;
    outFile.close();
    cout << "\nTo generate histograms of qj and pi, use the R scripts:" << endl << endl;
    cout << "     $ R CMD BATCH <R script>" << endl << endl;
    cout << "Analysis completed successfully ..." << endl << endl;
        
    // 7.12 - Print heat map of Matrix B as an SVG file
    Print_Heat_Map_B(outName10);

    // 7.13 - Print heat map of Matrix R as an SVG file
    Print_Heat_Map_R(outName11);

    // The program completed successfully
    return (0);
}
