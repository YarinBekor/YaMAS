import argparse
import json
import signal
import sys
from importlib.metadata import version, PackageNotFoundError # Modern replacement
from .dataset_downloading import download
from .dataset_downloading import continue_from
from .dataset_downloading import continue_from_fastq
from .prerun_configs import set_environment
from .dataset_downloading import download_qiita
from .dataset_downloading import download_fastq
from .parallel_download import connections_arg, DEFAULT_CONNECTIONS
from .parallel_samples import auto_or_number


def main():
    # Show progress at once, also when the output goes to a file
    sys.stdout.reconfigure(line_buffering=True)

    # When YaMAS is stopped or its terminal closes, end the way Ctrl-C does: also stop the samples
    # that are running. nohup ignores the closing of the terminal, and that stays so.
    for name in ("SIGTERM", "SIGHUP"):
        number = getattr(signal, name, None)
        if number and signal.getsignal(number) == signal.SIG_DFL:
            signal.signal(number, lambda received, frame: sys.exit(128 + received))

    # Initialize the argument parser with a description.
    parser = argparse.ArgumentParser(description='YMS package')
    
    # Modern version check for Python 3.13
    try:
        pkg_version = version("YMS")
    except PackageNotFoundError:
        pkg_version = "unknown"
        
    parser.add_argument('-v', '--version', action='version',
                        version='%(prog)s {version}'.format(version=pkg_version))

    parser.add_argument('--ready',nargs=1,choices=['Ubuntu', 'CentOS'], help='Type of Operating system')

    parser.add_argument('--qiita', nargs=3, metavar=("PREPROCESSED FASTQ PATH", "METADATA PATH", "DATA_TYPE"), help= "All can be found in https://qiita.ucsd.edu/ \n Where preprocessed fastq can be found? \n click the study description --> in the graph click on demultiplexed --> scroll down and download 'preprocessed fastq' \n Where metadata can be found? \n   click the study description --> download 'Prep info' ")

    parser.add_argument('--continue_from', nargs=3, metavar=('DATASET_ID','PATH', 'DATA_TYPE'), help='Continue processing from a specific path with a given data type')

    parser.add_argument('--continue_from_fastq', nargs=3, metavar=('DATASET_ID','PATH', 'DATA_TYPE'), help='Continue downloading from a specific path with a given data type')

    parser.add_argument('--fastq', nargs=4, metavar=("PREPROCESSED FASTQ PATH", "Barcodes.fastq.gz PATH","METADATA PATH", "DATA_TYPE"), help= "PREPROCESSED FASTQ PATH: the path of sequences.fastq.gz file \n Barcode.fastq.gz PATH: the path of barcodes.fastq.gz file \n METADATA PATH: the path of metadata file \n DATA_TYPE: 16S/18S/Shotgun")


    # Add an argument for specifying datasets to be downloaded.
    parser.add_argument('--download', nargs='+', help='Add datasets to be downloaded')

    # Add an argument for specifying the type of data to be downloaded (16S or Shotgun).
    parser.add_argument('--type', nargs=1, choices=['16S','18S', 'Shotgun'], help='Type of data to be downloaded')

    # Add an argument for specifying export parameters.
    parser.add_argument('--export', nargs=6, metavar=("origin_dir_path", "data_type", "start", "end", "classifier_file", "threads"),
                        help="Must provide: origin_dir_path, data_type, start, end, classifier_file, threads")

    parser.add_argument('--export-as-single', action='store_true',
                        help='Force single-end processing even if reverse reads exist (useful for salvaging data with no PE overlap)')

    # Add an argument for specifying the path to a configuration file.
    parser.add_argument('--config', help='Path to config file')

    # Add a flag for enabling verbose mode.
    parser.add_argument('--verbose', action='store_true', help='Enable verbose mode')
    parser.add_argument('--acc_list', nargs=1, help='Path to the accession list file, formatted as a text file with one accession per line.')
    parser.add_argument('--as_single', action='store_true', help='Process the data as single-end reads, instead of paired-end reads.')
   
   # Add arguments for running HUMAnN and specifying the number of threads.
    parser.add_argument('--threads', type=auto_or_number, default='auto', metavar='N|auto',
                        help='Total threads for internal tools (default: %(default)s, the threads that are free now)')
    parser.add_argument('--download-connections', type=connections_arg, default=DEFAULT_CONNECTIONS, metavar='N|auto',
                        help='Connections shared by all files of a --download (default: %(default)s). '
                             '"auto" tries several numbers during the download, measures the speed and keeps the best one.')
    parser.add_argument('--pathways', choices=['yes', 'no'], default='no', help='Generate HUMAnN pathways tables')
    parser.add_argument('--parallel-samples', type=auto_or_number, default='auto', metavar='N|auto',
                        help='Shotgun samples to process at the same time; they share --threads (default: %(default)s, '
                             'the fastest for the free cores and memory of this computer)')
    
    parser.add_argument("--clean", action="store_true", help="Remove host reads with KneadData (with FastQC) before downstream steps.")

    # Parse the command line arguments.
    args = parser.parse_args()

    if args.ready:
        set_environment(args.ready[0])

    if args.config:
        # If a config file path is provided, load the configuration from the file.
        with open(args.config) as f:
            config = json.load(f)
        specific_location = config.get('specific_location')
    else:
        # If no config file path is provided, use the default configuration bundled with the package.
        # Fixed for Python 3.13 (removes pkg_resources warning)
        import importlib.resources
        config_path = importlib.resources.files(__name__) / "config.json"
        with open(config_path) as f:
            config = json.load(f)
        specific_location = config.get('specific_location')

    if args.export:
        try:
            # MOVED IMPORT HERE: Lazy load only if export is requested
            from .export_data import export
            
            # Extract export parameters from the command line arguments.
            origin_dir = args.export[0]
            data_type= args.export[1]
            trim = args.export[2]
            trunc = args.export[3]
            classifier_file = args.export[4]
            threads = args.export[5]

            # Call the export function with the specified parameters.
            export(origin_dir, data_type, trim, trunc, classifier_file, threads, 
                   force_single_end=args.export_as_single)
        except ImportError as e:
            print(f"Error: Could not import export dependencies ({e}). "
                  "Ensure biopython, cutadapt, and other 16S deps are installed.")
        except IndexError:
            # Handle the case where the number of export arguments is insufficient.
            print(f"missing {len(args.export)-1} arguments")

    if args.download:
        if not args.type:
            # Ensure that a dataset type is specified when downloading datasets.
            raise ValueError("Missing dataset type. Use --type 16S/18S/Shotgun")
        else:
            # Extract the dataset type and iterate over the specified dataset names for downloading.
            data_type = args.type[0]

            acc_list= args.acc_list[0] if args.acc_list else None
            for dataset_name in args.download:
                download(dataset_name, data_type, acc_list,args.verbose, specific_location,args.as_single, 
                         threads=args.threads, pathways=args.pathways, clean=args.clean,
                         download_connections=args.download_connections, parallel_samples=args.parallel_samples)

    if args.continue_from_fastq:
        dataset_id= args.continue_from_fastq[0]
        continue_path = args.continue_from_fastq[1]
        data_type = args.continue_from_fastq[2]

        print(f"{continue_path}, {data_type}")
        if data_type == '16S' or data_type == '18S' or data_type == 'Shotgun':
            continue_from_fastq(dataset_id,continue_path, data_type, args.verbose, specific_location, 
                                threads=args.threads, pathways=args.pathways, clean=args.clean,
                                parallel_samples=args.parallel_samples)
        else:
        # Ensure that a dataset type is specified when downloading datasets.
            raise ValueError("Missing dataset type. Use --type 16S/18S/Shotgun")

    if args.continue_from:
        dataset_id= args.continue_from[0]
        continue_path= args.continue_from[1]
        data_type = args.continue_from[2]
        if data_type=='16S' or data_type=='18S' or data_type=='Shotgun':
            continue_from(dataset_id,continue_path,data_type, args.verbose, specific_location,
                          threads=args.threads, pathways=args.pathways, clean=args.clean,
                                parallel_samples=args.parallel_samples)
        else:
            # Ensure that a dataset type is specified when downloading datasets.
            raise ValueError("Missing dataset type. Use --type 16S/18S/Shotgun")

    if args.qiita:
        fastq_path = args.qiita[0]
        metadata_path = args.qiita[1]
        data_type = args.qiita[2]
        download_qiita(fastq_path, metadata_path, data_type, args.verbose)

    if args.fastq:
        fastq_path = args.fastq[0]
        barcode_path = args.fastq[1]
        metadata_path = args.fastq[2]
        data_type = args.fastq[3]
        download_fastq(fastq_path, barcode_path, metadata_path, data_type, args.verbose)
        
        
if __name__ == "__main__":
    main()