import csv
import os
import re

import pandas as pd

from hlapipeline.files.PeptideFileAdapterException import PeptideFileException


class PeptideFileAdapter:
    """
    Provides an extensible interface that can be used to standardize various different peptide input files.
    For example, if a different version of ProteomeDiscoverer is used, you can write a subclass that fixes it.
    There are several columns in particular that must be included. See the get_dataframe method for more info.
    """

    def __init__(self, absolute_file_path, allele: str = None):
        """
        Constructor. Sets important values for file adapter
        """
        self._data = None
        self._path = absolute_file_path
        self._allele = allele

    @staticmethod
    def _config_path():
        return os.path.abspath(os.path.join(
            os.path.dirname(__file__), "..", "..", "..", "config", "peptide_file_formats.csv"
        ))

    @classmethod
    def get_format_config_path(cls):
        return cls._config_path()

    @classmethod
    def _load_formats(cls, config_path=None):
        formats = {}
        with open(config_path or cls._config_path(), newline="", encoding="utf-8") as config_file:
            for row in csv.DictReader(config_file):
                format_id = int(row["format_id"])
                format_info = formats.setdefault(format_id, {
                    "format_id": format_id,
                    "format_name": row["format_name"],
                    "fields": {},
                })
                format_info["fields"][row["internal_name"]] = {
                    "aliases": [alias.strip() for alias in row["aliases"].split("|")],
                    "required": row["required"].strip().lower() == "yes",
                }
        return formats

    @staticmethod
    def _find_alias(columns, aliases):
        for alias in aliases:
            if alias.endswith("*"):
                prefix = alias[:-1]
                match = next((column for column in columns if str(column).startswith(prefix)), None)
            else:
                match = alias if alias in columns else None
            if match is not None:
                return match
        return None

    @staticmethod
    def _standardize_annotated_sequence(value):
        """Convert supported flanking-sequence formats to A.PEPTIDE.B."""
        if pd.isna(value):
            return ""
        for candidate in str(value).split(";"):
            candidate = candidate.strip()
            match = re.search(
                r"\[([A-Za-z]?)(-?)\]\.([A-Za-z]+)\.\[([A-Za-z]?)(-?)\]",
                candidate,
            )
            if match is None:
                match = re.search(
                    r"\(([A-Za-z]?)(-?)\).*?\]\s*([A-Za-z]+)\.\(([A-Za-z]?)(-?)\)",
                    candidate,
                )
            if match is not None:
                preceding, _preceding_terminal, peptide, trailing, _trailing_terminal = match.groups()
                # A trailing dash in [A-]/[S-] marks a terminal position but
                # the letter is still the available flanking residue.
                preceding = preceding if preceding else "-"
                trailing = trailing if trailing else "-"
                return f"{preceding.upper()}.{peptide.upper()}.{trailing.upper()}"
        return ""

    @classmethod
    def _detect_format(cls, columns):
        formats = cls._load_formats()
        best = None
        for format_info in formats.values():
            mapped_columns = {}
            missing = []
            for internal_name, field in format_info["fields"].items():
                column = cls._find_alias(columns, field["aliases"])
                if column is not None:
                    mapped_columns[internal_name] = column
                elif field["required"]:
                    missing.append(" or ".join(field["aliases"]))
            candidate = dict(format_info)
            candidate["columns"] = mapped_columns
            candidate["missing"] = missing
            candidate["importable"] = not missing
            if best is None or len(mapped_columns) > len(best["columns"]):
                best = candidate
        if best is None or not best["columns"]:
            return {
                "format_id": None,
                "format_name": "Unknown",
                "columns": {},
                "missing": ["a recognized peptide file format"],
                "importable": False,
            }
        return best

    def get_dataframe(self, row_limit=None) -> pd.DataFrame:
        """
        Standardizes the dataframe by loading it as a CSV or TSV and then adjusting/renaming columns that are required for
        further processing.
        The required columns are (in the format 'original in my format -> required standardized name'):
        Sequence -> HLAP_sequence
        RT -> HLAP_RT
        Master Protein Accessions -> HLAP_master_accessions
        Master Protein Descriptions -> HLAP_master_descriptions
        Length -> HLAP_length
        :throws PeptideFileException if the unicode formatting is not UTF-8 or UTF-16.
        """
        if not os.path.exists(self._path):
            raise PeptideFileException("File path " + str(self._path) + " does not exist.")
        self._data, _delimiter = self._read_input_file(self._path, nrows=row_limit)
        format_info = self._detect_format(self._data.columns)
        mapped_columns = format_info["columns"]

        def _clean_seq(an_seq):
            if an_seq == '':
                return ''
            part1 = an_seq[an_seq.index(".") + 1:]
            part2 = part1[:part1.index(".")]
            return part2

        # Normalize columns defined by the selected file format.
        if 'HLAP_sequence' in mapped_columns:
            sequence_column = mapped_columns['HLAP_sequence']
            if sequence_column == 'Annotated Sequence':
                self._data['HLAP_sequence'] = self._data[sequence_column].astype(str).apply(_clean_seq)
            else:
                self._data['HLAP_sequence'] = self._data[sequence_column].astype(str)
        # Sets HLAP_sequence from 'Sequence' or alternatively 'Annotated Sequence'. This is a REQUIRED column.
        elif 'Sequence' in self._data.columns:
            self._data['HLAP_sequence'] = self._data['Sequence'].astype(str)
        elif 'Annotated Sequence' in self._data.columns:
            self._data['HLAP_sequence'] = self._data['Annotated Sequence'].astype(str).apply(_clean_seq)
        else:
            raise PeptideFileException("Could not process " + str(self._path) + "because a sequence column could not "
                                                                                "be found.")
        if 'HLAP_annotated_sequence' in mapped_columns:
            self._data['HLAP_annotated_sequence'] = self._data[
                mapped_columns['HLAP_annotated_sequence']
            ].apply(self._standardize_annotated_sequence)
        elif 'Annotated Sequence' in self._data.columns:
            self._data['HLAP_annotated_sequence'] = self._data['Annotated Sequence'].apply(
                self._standardize_annotated_sequence
            )
        else:
            self._data['HLAP_annotated_sequence'] = ""

        # Attempt to find RT column. If absent, defragmentation cannot occur.
        if 'HLAP_RT' in mapped_columns:
            self._data['HLAP_RT'] = self._data[mapped_columns['HLAP_RT']]
        else:
            for name in self._data.columns:
                if name.startswith("RT"):
                    self._data['HLAP_RT'] = self._data[name]
                    break
        if 'HLAP_RT' not in self._data.columns:
            print("Warning: " + str(self._path) + " is missing an RT column.")

        # Attempt to add accession columns
        if 'HLAP_master_accessions' in mapped_columns:
            self._data['HLAP_master_accessions'] = self._data[mapped_columns['HLAP_master_accessions']].astype(str)
        elif 'Master Protein Accessions' in self._data.columns:
            self._data['HLAP_master_accessions'] = self._data['Master Protein Accessions'].astype(str)
        else:
            self._data['HLAP_master_accessions'] = ""
            print("Warning: " + str(self._path) + " is missing a master accessions column.")

        if 'HLAP_protein_accessions' in mapped_columns:
            self._data['HLAP_protein_accessions'] = self._data[mapped_columns['HLAP_protein_accessions']].astype(str)
        elif 'Protein Accessions' in self._data.columns:
            self._data['HLAP_protein_accessions'] = self._data['Protein Accessions'].astype(str)
        else:
            self._data['HLAP_protein_accessions'] = ""
            print("Warning: " + str(self._path) + " is missing a protein accessions column.")

        # Attempt to add description column.
        if 'HLAP_master_descriptions' in mapped_columns:
            self._data['HLAP_master_descriptions'] = self._data[mapped_columns['HLAP_master_descriptions']].astype(str)
        elif 'Master Protein Descriptions' in self._data.columns:
            self._data['HLAP_master_descriptions'] = self._data['Master Protein Descriptions'].astype(str)
        else:
            self._data['HLAP_master_descriptions'] = ""
            print("Warning: " + str(self._path) + " is missing a master descriptions column.")

        # Add a length column, either one that is already there or by processing HLAP_sequence.
        if 'HLAP_length' in mapped_columns:
            self._data['HLAP_length'] = self._data[mapped_columns['HLAP_length']].astype(int)
        elif 'length' in self._data.columns:
            self._data['HLAP_length'] = self._data['length'].astype(int)
        else:
            self._data = self._data.assign(HLAP_length=self._data['HLAP_sequence'].map(len))
        return self._data

    def get_preview(self, row_limit=20) -> pd.DataFrame:
        """Load a small, normalized preview for display in the GUI."""
        return self.get_dataframe(row_limit=row_limit)

    def get_total_rows(self) -> int:
        """Return the number of peptide rows without retaining the full input table."""
        data, _delimiter = self._read_input_file(self._path, usecols=[0])
        return len(data)

    @staticmethod
    def _read_input_file(path, nrows=None, usecols=None):
        """Read a comma- or tab-delimited file using UTF-8 or UTF-16."""
        for encoding in ("utf-8", "utf-16"):
            try:
                with open(path, "r", encoding=encoding, newline="") as input_file:
                    sample = input_file.read(8192)
                try:
                    delimiter = csv.Sniffer().sniff(sample, delimiters=",\t").delimiter
                except csv.Error:
                    delimiter = "\t" if path.lower().endswith((".tsv", ".txt")) else ","
                return pd.read_csv(
                    path, sep=delimiter, encoding=encoding, nrows=nrows, usecols=usecols
                ), delimiter
            except UnicodeDecodeError:
                continue
        raise PeptideFileException("Could not process " + str(path) + " because the encoding is unreadable. "
                                   "Only UTF-8 and UTF-16 are accepted.")

    @classmethod
    def inspect_file(cls, path):
        """Return file format and the columns needed for automatic processing."""
        try:
            data, delimiter = cls._read_input_file(path, nrows=0)
        except (OSError, PeptideFileException, pd.errors.ParserError):
            return {
                "format": "Unreadable",
                "importable": False,
                "missing": ["a readable CSV/TSV header"],
            }

        format_info = cls._detect_format(data.columns)
        return {
            "format": "CSV" if delimiter == "," else "TSV",
            "format_id": format_info["format_id"],
            "format_name": format_info["format_name"],
            "importable": format_info["importable"],
            "missing": format_info["missing"],
        }

    def get_allele(self) -> str:
        """
        Returns the HLA allele associated with the file, or an empty string when
        it cannot be inferred. The GUI supplies the value when needed.
        """
        if self._allele is not None:
            return self._allele
        name_spl = self.get_base_name().split("_")
        if len(name_spl) > 3 and name_spl[2] == "HLA":
            return "HLA_" + str(name_spl[3])
        print("Could not infer HLA allele for " + self._path)
        return ''

    def get_file_name(self) -> str:
        """
        Returns the filename overall (including extension)
        """
        return os.path.basename(self._path)  # Final

    def get_base_name(self) -> str:
        """
        Returns the 'base name', i.e. the file name without unnecessary extensions at the end.
        """
        filename = self.get_file_name()
        if filename.endswith("_PeptideGroups.txt"):
            return filename[:-len("_PeptideGroups.txt")]  # only if peptide group file...
        elif filename.endswith(".txt"):
            return filename[:-len(".txt")]
        else:
            return filename

    def get_date_created(self) -> str:
        """
        Returns the data the file was created, in my case inferred from the file name.
        """
        return self.get_base_name().split("_")[1]

    def get_cotransduced(self) -> str:
        """
        Returns the cotransduced peptides that can be inferred from the file name, IF it follows the correct format.
        """
        spl = self.get_base_name().split("_")
        if len(spl) > 4 and spl[4] != 'bRP' and 'bRP' in spl:
            return '-'.join(spl[4:spl.index('bRP')])
        else:
            return ''
