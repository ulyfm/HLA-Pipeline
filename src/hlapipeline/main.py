import os

from hlapipeline import HLAPipeline
from hlapipeline import LocalDatabase
from hlapipeline.files.OutputAdapter import OutputAdapter
from hlapipeline.files.PeptideFileAdapter import PeptideFileAdapter


EXCLUDE_DIRS = [
    'sp_peptides', 'spRM_peptides', 'frag_peptides', 'fragRM_peptides',
    'dup_peptides', 'final_peptides', 'final_peptides_8-14', 'image_output',
    'logo_results', 'dupRM_fragRM_spRM_peptides'
]


def run_pipeline(args, log=print):
    """Run the pipeline from GUI-provided settings and file metadata."""
    local_db = None
    if args.database:
        local_db = LocalDatabase.LocalDatabase(
            False, False, database_path=getattr(args, "database_path", None)
        )

    outputdir = args.output
    unionfile = args.union
    overviewfile = args.overview
    if unionfile == 'union_table.csv':
        unionfile = os.path.join(outputdir, unionfile)
    if overviewfile == 'final_table.csv':
        overviewfile = os.path.join(outputdir, overviewfile)

    output = OutputAdapter(outputdir, unionfile, overviewfile)
    for file_spec in args.files:
        path = file_spec['path']
        log("Processing " + path)
        peptide_file = PeptideFileAdapter(path, allele=file_spec['allele'])
        pipeline = HLAPipeline.HLAPipeline(
            output,
            peptide_file,
            local_db,
            mhc_class=file_spec.get('mhc_class', 'I'),
            class2_max_clusters=getattr(args, 'class2_max_clusters', 1),
            class2_frame_size=getattr(args, 'class2_frame_size', 9),
        )
        log("File loaded.")
        result = pipeline.get_result(
            args.remove_duplicates,
            args.remove_sp,
            args.remove_fragments,
            args.generate_length_piecharts,
            cotransduced_peptide=file_spec['cotransduced'],
            database_features=args.database
        )
        output.append_overview_data(result)
        detailed_table = pipeline.get_data_table()[[
            'HLAP_sequence', 'HLAP_annotated_sequence', 'HLAP_length', 'HLAP_master_accessions',
            'HLAP_protein_accessions', 'HLAP_master_descriptions'
        ]].copy()
        detailed_table['Count'] = 1
        log("HLA allele: " + result['HLA_allele'])
        detailed_table['Allele'] = result['HLA_allele']
        output.append_union_data(detailed_table)
        log("File finished processing.\n")

    output.save_union_file()
    log("Union file saved")
    output.save_overview_file()
    log("Overview file stored as final_table.csv")


def main():
    """Start the graphical application."""
    from hlapipeline.gui import launch_gui
    launch_gui()


if __name__ == '__main__':
    main()
