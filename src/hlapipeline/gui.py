"""Tkinter user interface for HLA-Pipeline."""

import contextlib
import os
import queue
import threading
import traceback
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from types import SimpleNamespace

import pandas as pd

from hlapipeline.main import EXCLUDE_DIRS, run_pipeline
from hlapipeline import LocalDatabase
from hlapipeline import util
from hlapipeline.files.PeptideFileAdapter import PeptideFileAdapter


class _QueueWriter:
    def __init__(self, messages, log_file):
        self.messages = messages
        self.log_file = log_file

    def write(self, text):
        if text:
            self.messages.put(text)
            if self.log_file is not None:
                self.log_file.write(text)
                self.log_file.flush()

    def flush(self):
        pass


class PipelineGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("HLA-Pipeline")
        self.root.minsize(900, 850)
        self.messages = queue.Queue()
        self.file_paths = {}
        self.file_status = {}
        self.file_selection = {}
        self.file_class = {}
        self.edit_entry = None
        self.path_vars = {}
        self.path_entries = {}
        self.manual_output_paths = {"union": False, "overview": False}
        self.manual_output_folder = False
        self.syncing_output_paths = False
        self.syncing_input_output = False
        self.log_frame = None
        self.table_frame = None
        self.option_vars = {}
        self._build()
        self.root.after(100, self._drain_messages)

    def _build(self):
        style = ttk.Style(self.root)
        style.configure(
            "Section.TLabelframe.Label",
            font=("TkDefaultFont", 13, "bold"),
            foreground="#7A1F3D",
        )
        style.configure("Load.TButton", font=("TkDefaultFont", 10, "bold"))
        style.configure("Run.TButton", font=("TkDefaultFont", 10, "bold"))
        frame = ttk.Frame(self.root, padding=12)
        frame.grid(sticky="nsew")
        self.root.columnconfigure(0, weight=1)
        self.root.rowconfigure(0, weight=1)
        frame.columnconfigure(0, weight=1)
        frame.rowconfigure(5, weight=1)

        ttk.Label(frame, text="HLA-Pipeline", font=("TkDefaultFont", 16, "bold")).grid(
            row=0, column=0, sticky="w", pady=(0, 10)
        )
        self._build_file_import(frame)
        self._build_settings(frame)
        self._build_database_annotation(frame)
        self._build_processing(frame)
        self._build_console(frame)

    def _build_file_import(self, parent):
        section = ttk.LabelFrame(parent, text="1. File Import", padding=8, style="Section.TLabelframe")
        section.grid(row=1, column=0, sticky="nsew")
        section.columnconfigure(1, weight=1)
        section.rowconfigure(2, weight=1)

        ttk.Label(section, text="Input folder or file").grid(row=0, column=0, sticky="w", padx=(0, 8))
        self.path_vars["input"] = tk.StringVar(value="")
        ttk.Entry(section, textvariable=self.path_vars["input"]).grid(
            row=0, column=1, sticky="ew"
        )
        ttk.Button(section, text="Folder...", command=self._choose_input_folder).grid(
            row=0, column=2, padx=(8, 0)
        )
        ttk.Button(section, text="File...", command=self._choose_input_file).grid(
            row=0, column=3, padx=(4, 0)
        )
        ttk.Button(section, text="Load", command=self._refresh_files, style="Load.TButton").grid(
            row=0, column=4, padx=(4, 0)
        )
        ttk.Button(section, text="Open format config...", command=self._open_format_config).grid(
            row=1, column=3, padx=(4, 0), pady=(6, 6)
        )

        self.option_vars["include_all_files"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(
            section, text="Include all files", variable=self.option_vars["include_all_files"],
            command=self._refresh_files
        ).grid(row=1, column=0, columnspan=3, sticky="w", pady=(6, 6))

        self.table_frame = ttk.Frame(section)
        self.table_frame.grid(row=2, column=0, columnspan=6, sticky="nsew")
        self.table_frame.columnconfigure(0, weight=1)
        self.table_frame.rowconfigure(0, weight=1)
        self.file_table = ttk.Treeview(
            self.table_frame,
            columns=("include", "file", "allele", "mhc_class", "cotransduced", "format"),
            show="headings",
            selectmode="browse",
        )
        self.file_table.heading("include", text="Include")
        self.file_table.heading("file", text="Input file")
        self.file_table.heading("allele", text="HLA allele")
        self.file_table.heading("mhc_class", text="MHC class")
        self.file_table.heading("cotransduced", text="Co-transduced proteins / regex")
        self.file_table.heading("format", text="Format")
        self.file_table.column("include", width=65, anchor="center", stretch=False)
        self.file_table.column("file", width=430, anchor="w")
        self.file_table.column("allele", width=150, anchor="w")
        self.file_table.column("mhc_class", width=90, anchor="center", stretch=False)
        self.file_table.column("cotransduced", width=280, anchor="w")
        self.file_table.column("format", width=80, anchor="center", stretch=False)
        self.file_table.grid(row=0, column=0, sticky="nsew")
        scrollbar = tk.Scrollbar(self.table_frame, orient="vertical", command=self.file_table.yview)
        scrollbar.grid(row=0, column=1, sticky="ns")
        self.file_table.configure(yscrollcommand=scrollbar.set)
        self.file_table.tag_configure("invalid-file", foreground="#999999")
        self.file_table.bind("<Button-1>", self._toggle_file_selection)
        self.file_table.bind("<Double-1>", self._edit_file_cell)

        ttk.Label(
            section, text="Double-click the allele, MHC class, or co-transduced cell to edit it.", foreground="#555555"
        ).grid(row=3, column=0, columnspan=6, sticky="w", pady=(6, 0))
        self.path_vars["input"].trace_add("write", self._sync_input_output)

    def _build_settings(self, parent):
        section = ttk.LabelFrame(parent, text="2. Settings", padding=8, style="Section.TLabelframe")
        section.grid(row=2, column=0, sticky="ew", pady=(8, 0))
        section.columnconfigure(1, weight=1)
        self._output_path_row(section, 0, "Output folder", "output", "", directory=True)
        self._output_path_row(section, 1, "Union CSV", "union", os.path.join("hla_files", "union_table.csv"), save_file=True)
        self._output_path_row(section, 2, "Overview CSV", "overview", os.path.join("hla_files", "final_table.csv"), save_file=True)
        self.path_vars["output"].trace_add("write", self._sync_output_paths)

        options = [
            ("remove_duplicates", "Remove duplicates"),
            ("remove_sp", "Remove sp peptides"),
            ("remove_fragments", "Remove fragments"),
            ("generate_length_piecharts", "Generate length pie charts and logos"),
        ]
        for index, (name, label) in enumerate(options):
            self.option_vars[name] = tk.BooleanVar(value=True)
            ttk.Checkbutton(section, text=label, variable=self.option_vars[name]).grid(
                row=3 + index, column=0, sticky="w", padx=(0, 20), pady=2
            )

        ttk.Label(section, text="Maximum class II logo clusters").grid(
            row=7, column=0, sticky="w", padx=(0, 8), pady=(6, 2)
        )
        self.option_vars["class2_max_clusters"] = tk.IntVar(value=1)
        tk.Spinbox(
            section,
            from_=1,
            to=10,
            width=5,
            textvariable=self.option_vars["class2_max_clusters"],
        ).grid(row=7, column=1, sticky="w", pady=(6, 2))

        ttk.Label(section, text="Class II alignment frame size").grid(
            row=8, column=0, sticky="w", padx=(0, 8), pady=(2, 2)
        )
        self.option_vars["class2_frame_size"] = tk.IntVar(value=9)
        tk.Spinbox(
            section,
            from_=2,
            to=50,
            width=5,
            textvariable=self.option_vars["class2_frame_size"],
        ).grid(row=8, column=1, sticky="w", pady=(2, 2))

    def _output_path_row(self, parent, row, label, name, default, directory=False, save_file=False):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=(0, 8), pady=3)
        self.path_vars[name] = tk.StringVar(value=default)
        entry = ttk.Entry(parent, textvariable=self.path_vars[name])
        entry.grid(row=row, column=1, sticky="ew", pady=3)
        self.path_entries[name] = entry
        if name in self.manual_output_paths:
            entry.bind("<KeyRelease>", lambda _event, path_name=name: self._mark_manual_path(path_name))
        elif name == "output":
            entry.bind("<KeyRelease>", self._mark_manual_output_folder)
        ttk.Button(parent, text="Browse...", command=lambda: self._choose_output(name, directory, save_file)).grid(
            row=row, column=2, padx=(8, 0), pady=3
        )

    def _mark_manual_path(self, name):
        if not self.syncing_output_paths:
            self.manual_output_paths[name] = True

    def _mark_manual_output_folder(self, _event=None):
        if not self.syncing_input_output:
            self.manual_output_folder = True

    def _sync_input_output(self, *_args):
        if self.syncing_input_output or self.manual_output_folder:
            return
        input_path = self.path_vars["input"].get().strip()
        if not input_path:
            return
        if os.path.isfile(input_path) or os.path.splitext(input_path)[1]:
            output_dir = os.path.dirname(input_path) or "."
        else:
            output_dir = input_path
        self.syncing_input_output = True
        try:
            self.path_vars["output"].set(output_dir)
        finally:
            self.syncing_input_output = False

    def _sync_output_paths(self, *_args):
        if self.syncing_output_paths:
            return
        output_dir = self.path_vars["output"].get().strip()
        if not output_dir:
            return
        self.syncing_output_paths = True
        try:
            for name, filename in (("union", "union_table.csv"), ("overview", "final_table.csv")):
                if not self.manual_output_paths[name]:
                    self.path_vars[name].set(os.path.join(output_dir, filename))
        finally:
            self.syncing_output_paths = False

    def _build_database_annotation(self, parent):
        section = ttk.LabelFrame(
            parent, text="3. Database annotation", padding=8, style="Section.TLabelframe"
        )
        section.grid(row=3, column=0, sticky="ew", pady=(8, 0))
        section.columnconfigure(1, weight=1)

        self.option_vars["database"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(
            section, text="Use database features", variable=self.option_vars["database"]
        ).grid(row=0, column=0, columnspan=3, sticky="w", pady=(0, 4))

        ttk.Label(section, text="Aggregated cached database file").grid(
            row=1, column=0, sticky="w", padx=(0, 8), pady=3
        )
        self.path_vars["database_path"] = tk.StringVar(
            value=LocalDatabase.LocalDatabase.default_database_path()
        )
        ttk.Entry(section, textvariable=self.path_vars["database_path"]).grid(
            row=1, column=1, sticky="ew", pady=3
        )
        ttk.Button(section, text="Browse...", command=self._choose_database_file).grid(
            row=1, column=2, padx=(8, 0), pady=3
        )

        self.database_update_button = ttk.Button(
            section, text="Update local database", command=self._start_database_update
        )
        self.database_update_button.grid(row=2, column=0, sticky="w", pady=(4, 0))

    def _build_processing(self, parent):
        section = ttk.LabelFrame(parent, text="4. Processing", padding=8, style="Section.TLabelframe")
        section.grid(row=4, column=0, sticky="ew", pady=(8, 0))
        controls = ttk.Frame(section)
        controls.pack(fill="x")
        self.run_button = ttk.Button(
            controls, text="Run pipeline", command=self._start, style="Run.TButton"
        )
        self.run_button.pack(side="left")

    def _build_console(self, parent):
        section = ttk.LabelFrame(parent, text="Console", padding=8, style="Section.TLabelframe")
        section.grid(row=5, column=0, sticky="nsew", pady=(8, 0))
        section.columnconfigure(0, weight=1)
        section.rowconfigure(0, weight=1)
        self.log_frame = ttk.Frame(section)
        self.log_frame.grid(row=0, column=0, sticky="nsew")
        self.log_frame.columnconfigure(0, weight=1)
        self.log_frame.rowconfigure(0, weight=1)
        self.log = tk.Text(self.log_frame, height=10, wrap="word", state="disabled")
        self.log.grid(row=0, column=0, sticky="nsew")
        log_scrollbar = tk.Scrollbar(self.log_frame, orient="vertical", command=self.log.yview)
        log_scrollbar.grid(row=0, column=1, sticky="ns")
        self.log.configure(yscrollcommand=log_scrollbar.set)
        ttk.Button(section, text="Clear log", command=self._clear_log).grid(
            row=1, column=0, sticky="e", pady=(6, 0)
        )

    def _choose_input_folder(self):
        selected = filedialog.askdirectory()
        if selected:
            self.path_vars["input"].set(selected)
            self._refresh_files()

    def _choose_input_file(self):
        selected = filedialog.askopenfilename(
            filetypes=[
                ("Peptide and delimited files", ("*PeptideGroups.txt", "*.csv", "*.tsv", "*.txt")),
                ("CSV files", "*.csv"),
                ("TSV files", "*.tsv"),
                ("Text files", "*.txt"),
                ("All files", "*"),
            ]
        )
        if selected:
            self.path_vars["input"].set(selected)
            self._refresh_files()

    def _choose_output(self, name, directory, save_file):
        if directory:
            selected = filedialog.askdirectory()
        elif save_file:
            selected = filedialog.asksaveasfilename(
                defaultextension=".csv", filetypes=[("CSV files", "*.csv"), ("All files", "*")]
            )
        else:
            selected = ""
        if selected:
            if name in self.manual_output_paths:
                self.manual_output_paths[name] = True
            elif name == "output":
                self.manual_output_folder = True
            self.path_vars[name].set(selected)

    def _choose_database_file(self):
        selected = filedialog.asksaveasfilename(
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv"), ("All files", "*")],
        )
        if selected:
            self.path_vars["database_path"].set(selected)

    @staticmethod
    def _base_name(path):
        name = os.path.basename(path)
        if name.endswith("_PeptideGroups.txt"):
            return name[:-len("_PeptideGroups.txt")]
        if name.endswith(".txt"):
            return name[:-len(".txt")]
        return name

    @classmethod
    def _infer_allele(cls, path):
        parts = cls._base_name(path).split("_")
        if len(parts) > 3 and parts[2] == "HLA":
            return "HLA_" + parts[3]
        return ""

    @classmethod
    def _infer_cotransduced(cls, path):
        parts = cls._base_name(path).split("_")
        if len(parts) > 4 and "bRP" in parts and parts[4] != "bRP":
            return "-".join(parts[4:parts.index("bRP")])
        return ""

    def _refresh_files(self):
        input_path = self.path_vars["input"].get().strip()
        for item in self.file_table.get_children():
            self.file_table.delete(item)
        self.file_paths.clear()
        self.file_status.clear()
        self.file_selection.clear()
        self.file_class.clear()
        if not input_path:
            return
        files = util.get_flat_files([input_path], EXCLUDE_DIRS, False)
        if not self.option_vars["include_all_files"].get():
            files = [
                path for path in files
                if path.endswith("PeptideGroups.txt") or path.lower().endswith((".csv", ".tsv"))
            ]
        for index, path in enumerate(files):
            item = str(index)
            self.file_paths[item] = path
            status = PeptideFileAdapter.inspect_file(path)
            self.file_status[item] = status
            self.file_selection[item] = status["importable"]
            self.file_class[item] = "I"
            format_id = status["format_id"] if status["format_id"] is not None else "?"
            format_display = f"{format_id} ({'✓' if status['importable'] else '✗'})"
            self.file_table.insert(
                "", "end", iid=item,
                values=(
                    "☑" if status["importable"] else "☐",
                    path,
                    self._infer_allele(path),
                    self.file_class[item],
                    self._infer_cotransduced(path),
                    format_display,
                ),
                tags=() if status["importable"] else ("invalid-file",),
            )

    def _open_format_config(self):
        config_path = PeptideFileAdapter.get_format_config_path()
        if not os.path.exists(config_path):
            messagebox.showerror("Format configuration missing", config_path)
            return
        try:
            config = pd.read_csv(config_path, dtype=str).fillna("")
        except Exception as error:
            messagebox.showerror("Format configuration unavailable", str(error))
            return

        columns = ["format_id", "format_name", "internal_name", "aliases", "required"]
        config = config.reindex(columns=columns)
        preview = tk.Toplevel(self.root)
        preview.title("Peptide file format configuration")
        preview.minsize(900, 350)
        preview.columnconfigure(0, weight=1)
        preview.rowconfigure(1, weight=1)

        ttk.Label(
            preview,
            text="Aliases are mapped to the standardized internal HLAP column names.",
        ).grid(row=0, column=0, sticky="w", padx=8, pady=(8, 0))

        table_frame = ttk.Frame(preview, padding=8)
        table_frame.grid(row=1, column=0, sticky="nsew")
        table_frame.columnconfigure(0, weight=1)
        table_frame.rowconfigure(0, weight=1)
        table = ttk.Treeview(table_frame, columns=columns, show="headings")
        headings = {
            "format_id": "Format ID",
            "format_name": "Format name",
            "internal_name": "Internal HLAP column",
            "aliases": "Accepted aliases",
            "required": "Required",
        }
        widths = {
            "format_id": 80,
            "format_name": 220,
            "internal_name": 190,
            "aliases": 340,
            "required": 80,
        }
        for column in columns:
            table.heading(column, text=headings[column])
            table.column(column, width=widths[column], anchor="w")
        for values in config.itertuples(index=False, name=None):
            table.insert("", "end", values=values)
        table.grid(row=0, column=0, sticky="nsew")

        vertical_scrollbar = tk.Scrollbar(table_frame, orient="vertical", command=table.yview)
        vertical_scrollbar.grid(row=0, column=1, sticky="ns")
        horizontal_scrollbar = tk.Scrollbar(table_frame, orient="horizontal", command=table.xview)
        horizontal_scrollbar.grid(row=1, column=0, sticky="ew")
        table.configure(
            yscrollcommand=vertical_scrollbar.set,
            xscrollcommand=horizontal_scrollbar.set,
        )

        ttk.Button(preview, text="Close", command=preview.destroy).grid(
            row=2, column=0, sticky="e", padx=8, pady=(0, 8)
        )
        preview.transient(self.root)

    def _toggle_file_selection(self, event):
        if self.file_table.identify_region(event.x, event.y) != "cell":
            return
        item = self.file_table.identify_row(event.y)
        column = self.file_table.identify_column(event.x)
        if not item:
            return
        status = self.file_status[item]
        if column == "#6" and not status["importable"]:
            missing = "\n".join("• " + column_name for column_name in status["missing"])
            messagebox.showinfo(
                "File cannot be imported",
                "This file is missing the following required columns or information:\n\n" + missing,
            )
            return
        if column != "#1" or not status["importable"]:
            return
        self.file_selection[item] = not self.file_selection[item]
        values = list(self.file_table.item(item, "values"))
        values[0] = "☑" if self.file_selection[item] else "☐"
        self.file_table.item(item, values=values)

    def _edit_file_cell(self, event):
        row = self.file_table.identify_row(event.y)
        column = self.file_table.identify_column(event.x)
        if row and column == "#2":
            self._show_file_preview(row)
            return
        if not row or column not in ("#3", "#4", "#5"):
            return
        bounds = self.file_table.bbox(row, column)
        if not bounds:
            return
        if self.edit_entry is not None:
            self.edit_entry.destroy()
        x, y, width, height = bounds
        values = list(self.file_table.item(row, "values"))
        value_index = {"#3": 2, "#4": 3, "#5": 4}[column]
        if column == "#4":
            self.edit_entry = ttk.Combobox(self.file_table, values=("I", "II"), state="readonly")
            self.edit_entry.set(values[value_index] if values[value_index] in ("I", "II") else "I")
        else:
            self.edit_entry = ttk.Entry(self.file_table)
            self.edit_entry.insert(0, values[value_index])
            self.edit_entry.select_range(0, "end")
        self.edit_entry.place(x=x, y=y, width=width, height=height)
        self.edit_entry.focus_set()

        def save_edit(_event=None):
            value = self.edit_entry.get().strip()
            if column == "#4" and value not in ("I", "II"):
                value = "I"
            values[value_index] = value
            if column == "#4":
                self.file_class[row] = value
            self.file_table.item(row, values=values)
            self.edit_entry.destroy()
            self.edit_entry = None

        self.edit_entry.bind("<Return>", save_edit)
        self.edit_entry.bind("<FocusOut>", save_edit)

    def _show_file_preview(self, item):
        path = self.file_paths[item]
        try:
            adapter = PeptideFileAdapter(path)
            data = adapter.get_preview(row_limit=20)
            total_rows = adapter.get_total_rows()
        except Exception as error:
            messagebox.showerror("Preview unavailable", str(error))
            return

        columns = [column for column in data.columns if str(column).startswith("HLAP_")]
        preview = tk.Toplevel(self.root)
        preview.title("Preview: " + os.path.basename(path))
        preview.minsize(850, 350)
        preview.columnconfigure(0, weight=1)
        preview.rowconfigure(1, weight=1)

        ttk.Label(
            preview,
            text=f"Displaying {len(data)} of {total_rows} total peptides",
        ).grid(row=0, column=0, sticky="w", padx=8, pady=(8, 0))

        table_frame = ttk.Frame(preview, padding=8)
        table_frame.grid(row=1, column=0, sticky="nsew")
        table_frame.columnconfigure(0, weight=1)
        table_frame.rowconfigure(0, weight=1)
        table = ttk.Treeview(table_frame, columns=columns, show="headings")
        for column in columns:
            table.heading(column, text=column)
            table.column(column, width=180, anchor="w")
        for values in data[columns].itertuples(index=False, name=None):
            table.insert(
                "", "end",
                values=tuple("" if pd.isna(value) else str(value) for value in values),
            )
        table.grid(row=0, column=0, sticky="nsew")

        vertical_scrollbar = tk.Scrollbar(table_frame, orient="vertical", command=table.yview)
        vertical_scrollbar.grid(row=0, column=1, sticky="ns")
        horizontal_scrollbar = tk.Scrollbar(table_frame, orient="horizontal", command=table.xview)
        horizontal_scrollbar.grid(row=1, column=0, sticky="ew")
        table.configure(
            yscrollcommand=vertical_scrollbar.set,
            xscrollcommand=horizontal_scrollbar.set,
        )

        ttk.Button(preview, text="Close", command=preview.destroy).grid(
            row=2, column=0, sticky="e", padx=8, pady=(0, 8)
        )
        preview.transient(self.root)

    def _make_args(self):
        files = []
        skipped_files = []
        missing_alleles = []
        for item in self.file_table.get_children():
            values = self.file_table.item(item, "values")
            path = self.file_paths[item]
            if not self.file_selection[item]:
                skipped_files.append(path)
                continue
            if not self.file_status[item]["importable"]:
                skipped_files.append(path)
                continue
            allele = values[2].strip()
            if not allele:
                missing_alleles.append(path)
            files.append({
                "path": path,
                "allele": allele,
                "mhc_class": values[3].strip() or "I",
                "cotransduced": values[4].strip(),
            })
        if not files:
            if skipped_files:
                raise ValueError("No importable files are available to run.")
            raise ValueError("Choose an input file or folder first.")
        return SimpleNamespace(
            files=files,
            skipped_files=skipped_files,
            missing_alleles=missing_alleles,
            output=self.path_vars["output"].get().strip(),
            union=self.path_vars["union"].get().strip(),
            overview=self.path_vars["overview"].get().strip(),
            database=self.option_vars["database"].get(),
            database_path=self.path_vars["database_path"].get().strip(),
            remove_duplicates=self.option_vars["remove_duplicates"].get(),
            remove_sp=self.option_vars["remove_sp"].get(),
            remove_fragments=self.option_vars["remove_fragments"].get(),
            generate_length_piecharts=self.option_vars["generate_length_piecharts"].get(),
            class2_max_clusters=self.option_vars["class2_max_clusters"].get(),
            class2_frame_size=self.option_vars["class2_frame_size"].get(),
        )

    def _start(self):
        try:
            args = self._make_args()
        except ValueError as error:
            messagebox.showerror("Invalid settings", str(error))
            return
        if args.database:
            if not args.database_path:
                messagebox.showerror(
                    "Invalid settings", "Choose a location for the cached database file."
                )
                return
            if not LocalDatabase.LocalDatabase.database_exists(args.database_path):
                download = messagebox.askyesno(
                    "Database download required",
                    "The cached database table (go_cc_table.csv) was not found.\n\n"
                    "Run the database download feature now?",
                )
                if download:
                    self._start_database_update()
                return
        if args.missing_alleles:
            files = "\n".join("• " + path for path in args.missing_alleles)
            proceed = messagebox.askyesno(
                "HLA allele not specified",
                "The following imported files have no HLA allele:\n\n"
                + files
                + "\n\nContinue without assigning an allele?",
            )
            if not proceed:
                return
        self.run_button.configure(state="disabled")
        for path in args.skipped_files:
            self._write("Skipping non-importable file: " + path + "\n")
        self._write("Starting pipeline...\n")
        threading.Thread(target=self._run, args=(args,), daemon=True).start()

    def _run(self, args):
        output_dir = args.output or "."
        os.makedirs(output_dir, exist_ok=True)
        log_path = os.path.join(output_dir, "hla_pipeline_run.log")
        try:
            with open(log_path, "w", encoding="utf-8") as log_file:
                writer = _QueueWriter(self.messages, log_file)
                with contextlib.redirect_stdout(writer), contextlib.redirect_stderr(writer):
                    run_pipeline(args)
            self.messages.put("Run log saved to " + log_path + "\n")
            self.messages.put(("done", None))
        except Exception:
            error = traceback.format_exc()
            self.messages.put(("error", error))
            try:
                with open(log_path, "a", encoding="utf-8") as log_file:
                    log_file.write(error)
            except OSError:
                pass

    def _start_database_update(self):
        database_path = self.path_vars["database_path"].get().strip()
        if not database_path:
            messagebox.showerror("Invalid settings", "Choose a location for the cached database file.")
            return
        self.database_update_button.configure(state="disabled")
        self._write("Starting local database update...\n")
        threading.Thread(
            target=self._update_database, args=(database_path,), daemon=True
        ).start()

    def _update_database(self, database_path):
        database_path = os.path.abspath(database_path)
        log_path = os.path.join(os.path.dirname(database_path) or ".", "hla_database_update.log")
        try:
            os.makedirs(os.path.dirname(database_path) or ".", exist_ok=True)
            with open(log_path, "w", encoding="utf-8") as log_file:
                writer = _QueueWriter(self.messages, log_file)
                with contextlib.redirect_stdout(writer), contextlib.redirect_stderr(writer):
                    LocalDatabase.LocalDatabase(True, False, database_path=database_path)
            self.messages.put(("database_done", log_path))
        except Exception:
            error = traceback.format_exc()
            self.messages.put(("database_error", error))
            try:
                with open(log_path, "a", encoding="utf-8") as log_file:
                    log_file.write(error)
            except OSError:
                pass

    def _drain_messages(self):
        try:
            while True:
                message = self.messages.get_nowait()
                if isinstance(message, tuple):
                    if message[0] in ("done", "error"):
                        self.run_button.configure(state="normal")
                    elif message[0] in ("database_done", "database_error"):
                        self.database_update_button.configure(state="normal")
                    if message[0] == "error":
                        self._write(message[1])
                        messagebox.showerror("Pipeline failed", "The pipeline stopped. See the log for details.")
                    elif message[0] == "done":
                        self._write("\nPipeline finished successfully.\n")
                    elif message[0] == "database_error":
                        self._write(message[1])
                        messagebox.showerror(
                            "Database update failed",
                            "The database update stopped. See the Console for details.",
                        )
                    elif message[0] == "database_done":
                        self._write("\nLocal database update finished.\n")
                        self._write("Database update log saved to " + message[1] + "\n")
                else:
                    self._write(message)
        except queue.Empty:
            pass
        self.root.after(100, self._drain_messages)

    def _write(self, text):
        was_at_bottom = self.log.yview()[1] >= 0.999
        self.log.configure(state="normal")
        self.log.insert("end", text)
        self.log.configure(state="disabled")
        if was_at_bottom:
            self.log.see("end")

    def _clear_log(self):
        self.log.configure(state="normal")
        self.log.delete("1.0", "end")
        self.log.configure(state="disabled")


def launch_gui():
    root = tk.Tk()
    PipelineGUI(root)
    root.mainloop()
