# read in a fastq file, calculate GC content for each read and return the result.
from typing import List, Tuple


def calc_gc_fastq(fastq_fp) -> dict:
    gc_dict = {}

    with open(fastq_fp, "r") as fastq:
        for line in fastq:
            line = line.strip()
            if line.startswith("@"):  # header line
                seq_id = line.replace("@", "")
            if line.isalpha():
                gc = sum(1 for char in line if char.lower() in ["g", "c"])
                gc_content = gc / len(line)
                gc_dict[seq_id] = gc_content

    return gc_dict


def llm1_calculate_gc_content(file_path):
    """
    Reads a FASTQ file and calculates GC content for each read.
    Returns a list of GC content percentages (0-100) for each read.
    """
    gc_contents = []
    with open(file_path, "r") as f:
        while True:
            header = f.readline()
            if not header:
                break  # End of file
            seq = f.readline().strip()
            f.readline()  # Plus line
            f.readline()  # Quality line

            if seq:
                gc_count = (
                    seq.count("G") + seq.count("C") + seq.count("g") + seq.count("c")
                )
                gc_content = (gc_count / len(seq)) * 100 if len(seq) > 0 else 0
                gc_contents.append(gc_content)
    return gc_contents


def llm2_calculate_gc_content(fastq_file):
    """
    Reads a FASTQ file and calculates the GC content for each read.

    Args:
        fastq_file (str): Path to the FASTQ file

    Returns:
        list: List of tuples containing (read_id, gc_content)
        where gc_content is a float (0-100) representing the percentage
    """
    gc_results = []

    try:
        with open(fastq_file, "r") as f:
            while True:
                # Read the four lines of a FASTQ record
                read_id = f.readline().strip()
                if not read_id:  # End of file
                    break

                sequence = f.readline().strip()
                plus_line = f.readline().strip()
                quality = f.readline().strip()

                # Verify FASTQ format
                if not (read_id.startswith("@") and plus_line.startswith("+")):
                    raise ValueError(f"Invalid FASTQ format at read: {read_id}")

                # Calculate GC content
                sequence = sequence.upper()
                gc_count = sequence.count("G") + sequence.count("C")
                total_bases = len(sequence)

                if total_bases > 0:
                    gc_content = (gc_count / total_bases) * 100
                else:
                    gc_content = 0.0

                gc_results.append((read_id, gc_content))

        return gc_results

    except FileNotFoundError:
        print(f"Error: File '{fastq_file}' not found")
        return []
    except Exception as e:
        print(f"Error processing FASTQ file: {str(e)}")
        return []


def llm3_calculate_gc_content(filepath: str) -> List[Tuple[str, float]]:
    """
    Reads a FASTQ file, calculates the GC content for each read, and returns the results.

    Args:
        filepath: The full path to the FASTQ file.

    Returns:
        A list of tuples, where each tuple contains the read identifier (header)
        and its corresponding GC content as a float.
        Returns an empty list if the file cannot be read or is empty.
    """
    results: List[Tuple[str, float]] = []
    try:
        with open(filepath, "r") as f:
            while True:
                # 1. Read the header line
                header = f.readline().strip()
                if not header:
                    break  # End of file

                # 2. Read the sequence line
                sequence = f.readline().strip()

                # 3. Read the '+' separator line
                f.readline()

                # 4. Read the quality score line
                f.readline()

                if sequence:
                    # Calculate GC content
                    g_count = sequence.upper().count("G")
                    c_count = sequence.upper().count("C")
                    total_bases = len(sequence)

                    if total_bases == 0:
                        gc_percentage = 0.0
                    else:
                        gc_percentage = ((g_count + c_count) / total_bases) * 100

                    results.append((header, gc_percentage))

    except FileNotFoundError:
        print(f"Error: The file '{filepath}' was not found.")
        return []
    except Exception as e:
        print(f"An error occurred: {e}")
        return []

    return results


def llm4_calculate_gc_content_from_fastq(fastq_file):
    """
    Read a FASTQ file and calculate GC content for each read.

    Args:
        fastq_file (str): Path to the FASTQ file

    Returns:
        list: List of tuples containing (read_id, gc_content_percentage)
    """
    results = []

    try:
        with open(fastq_file, "r") as file:
            while True:
                # Read four lines at a time (FASTQ format)
                header = file.readline().strip()
                if not header:  # End of file
                    break

                sequence = file.readline().strip()
                plus_line = file.readline().strip()
                quality = file.readline().strip()

                # Validate FASTQ format
                if not header.startswith("@") or not plus_line.startswith("+"):
                    raise ValueError("Invalid FASTQ format")

                # Extract read ID (remove @ symbol)
                read_id = header[1:].split()[0]  # Take first part before any whitespace

                # Calculate GC content inline
                if sequence:
                    sequence_upper = sequence.upper()
                    gc_count = sequence_upper.count("G") + sequence_upper.count("C")
                    gc_percentage = round((gc_count / len(sequence)) * 100, 2)
                else:
                    gc_percentage = 0.0

                results.append((read_id, gc_percentage))

    except FileNotFoundError:
        print(f"Error: File '{fastq_file}' not found")
        return []
    except Exception as e:
        print(f"Error reading FASTQ file: {e}")
        return []

    return results


def main():
    print(calc_gc_fastq("example.fastq"))
    print(llm1_calculate_gc_content("example.fastq"))
    print(llm2_calculate_gc_content("example.fastq"))
    print(llm3_calculate_gc_content("example.fastq"))
    print(llm4_calculate_gc_content_from_fastq("example.fastq"))

    return


if __name__ == "__main__":
    main()
