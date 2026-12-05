from fpdf import FPDF
import requests
import re as regex
import pubchempy as pcp
from urllib.parse import quote
import tkinter as tk
from tkinter import messagebox, ttk, filedialog
import time



APP_NAME: str = "ReubenTag - Chemical Labeling Tool"
APP_LAST_UPDATED: str = "12/4/2026"
APP_VERSION: str = "0.90"
APP_AUTHOR: str = "Rim032"

PDF_NAME: str = f"untitled_chemical_label_sheet"
PDF_FONT_SIZE: int = 11
GHS_IMG_DIMENSIONS: int = 14
LABEL_ADDITIONAL_DETAILS: bool = False

SETTINGS_MAX_FONT_SIZE: int = 16
SETTINGS_MIN_FONT_SIZE: int = 8
SETTINGS_MAX_IMG_SIZE: int = 18
SETTINGS_MIN_IMG_SIZE: int = 10
GUI_BACKGROUND_COLOR: str = "#ba1833" #ba1833 #32a852 #c443aa
SETTINGS_FONT_SELECTION: list[str] = ["Times", "Arial", "Courier", "Helvetica"]
 
PDF_X_BUFF: int = 128
PDF_Y_BUFF: int = 32
PDF_NP_LIMIT: int = 9

PUBCHEM_SVR_CALL_COUNT: int = 0
PUBCHEM_SVR_WARNING_COUNT: int = 0

log_types: list = [
    "LOG",
    "ERROR",
    "WARNING"
]
ghs_symbols: list = [
    "resources\ghs_acute_toxicity.png",
    "resources\ghs_carcinogen.png",
    "resources\ghs_compressed_gas.png",
    "resources\ghs_corrosive.png",
    "resources\ghs_environmental_hazard.png",
    "resources\ghs_explosive.png",
    "resources\ghs_flammable.png",
    "resources\ghs_irritant.png",
    "resources\ghs_oxidizer.png",
]




def set_gui_log_callback(callback) -> None:
    global _gui_log_callback
    _gui_log_callback = callback

    
def print_log(log_type: int, message: str) -> None:
    if message is None or log_type is None:
        return
    formatted_msg = f"[{log_types[log_type]}] - {message}"
    print(formatted_msg)
    
    if _gui_log_callback is not None:
        _gui_log_callback(formatted_msg)


def process_id_list(compound_ids: str) -> list[str]:
    if compound_ids is None:
        print_log(1, "Invalid list of compounds entered.")
        return
    cleaned_ids = regex.sub(r'\s*;\s*', ';', compound_ids)
    cleaned_ids += ";"
    
    formatted_compounds: list[str] = []
    _individual_comp: str = ""
    
    for i in range(len(cleaned_ids)):
        if cleaned_ids[i] != ";":
            _individual_comp += cleaned_ids[i]
        else:
            if _individual_comp != "":
                formatted_compounds.append(_individual_comp)
                _individual_comp = ""

    return formatted_compounds
        
        
        


def format_ghs_list(hazard_list: list[str]) -> list[str]:
    if hazard_list is None:
        print_log(1, "Invalid hazard list passed.")
        return
    new_hazard_list: list[int] = []
    
    for i in range(len(hazard_list)):
        new_hazard_list.append(get_ghs_index(hazard_list[i]))
    return new_hazard_list


def get_ghs_index(hazard_name: str) -> int:
    if hazard_name is None:
        print_log(1, "Invalid hazard name passed.")
        return

    match hazard_name:
        case "Acute Toxic":
            return 0
        case "Health Hazard":
            return 1
        case "Compressed Gas":
            return 2
        case "Corrosive":
            return 3
        case "Environmental Hazard":
            return 4
        case "Explosive":
            return 5
        case "Flammable":
            return 6
        case "Irritant":
            return 7
        case "Oxidizer":
            return 8
        case _:
            return 7



class CompoundDataFetcher():
    def get_compound_data(self, compound_name: str) -> list[str]:
        if compound_name is None:
            print_log(1, "Invalid compound name passed.")
            return

        comp_gen_info = self.get_pubchem_info(compound_name)
        comp_hazards = self.get_pubchem_hazards(compound_name)

        if comp_gen_info is not None and comp_hazards is not None:
            return comp_gen_info, comp_hazards


    def get_pubchem_info(self, compound_name: str) -> list[str]:
        if compound_name is None:
            print_log(1, "Invalid compound name passed.")
            return
        
        global PUBCHEM_SVR_CALL_COUNT
        global PUBCHEM_SVR_WARNING_COUNT
        
        if PUBCHEM_SVR_CALL_COUNT % 25 == 0:
            time.sleep(5)

        try:
            pcp_comp_results: list = pcp.get_compounds(compound_name, 'name')
            if pcp_comp_results is not None:
                comp_info: list = pcp_comp_results[0]
                comp_cas_number = self.format_name_to_cas(comp_info.synonyms)
                
                arranged_data: list[str] = [comp_info.synonyms[0].capitalize(), comp_cas_number, comp_info.molecular_formula, comp_info.molecular_weight]
                PUBCHEM_SVR_CALL_COUNT += 1
                return arranged_data
        except Exception as err:
            error_msg: str = str(err)
            print_log(1, f"API Issue. {error_msg}.")
            if "503" in error_msg or "429" in error_msg:
                PUBCHEM_SVR_WARNING_COUNT += 1
                resting_time: int = 15*PUBCHEM_SVR_WARNING_COUNT

                print_log(2, f"Temporarily resting PubChem requests for {resting_time} seconds due to overwhelming traffic.")
                if PUBCHEM_SVR_WARNING_COUNT > 4:
                    PUBCHEM_SVR_WARNING_COUNT = 0
                time.sleep(resting_time)

   
    def format_name_to_cas(self, synonym_list: list) -> str:
        if synonym_list is None:
            print_log(1, "Invalid PubChem synonym list passed.")
            return
        cas_pattern = regex.compile(r'^\d{2,7}-\d{2}-\d$')
        
        isolated_cas_num: str = next((syn for syn in synonym_list if cas_pattern.match(syn)), "")
        formatted_cas_num = "".join(isolated_cas_num)
        return formatted_cas_num


    def get_pubchem_hazards(self, compound_name: str) -> list[str]:
        if not compound_name:
            return set()

        try:
            encoded_name = quote(compound_name)
            base_pug = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
            cid_url = f"{base_pug}/compound/name/{encoded_name}/cids/JSON"
            
            cid_resp = requests.get(cid_url)
            if cid_resp.status_code == 404:
                return set()
            cid_resp.raise_for_status()
            
            cids = cid_resp.json().get("IdentifierList", {}).get("CID", [])
            if not cids:
                return list()
            
            cid = cids[0]
            ghs_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading=GHS+Classification"
            ghs_resp = requests.get(ghs_url)
            
            if ghs_resp.status_code == 404:
                return set()
            ghs_resp.raise_for_status()
            
            data = ghs_resp.json()
            pictograms = set()

            def extract_info(sections):
                for section in sections:
                    if "Section" in section:
                        extract_info(section["Section"])
                        
                    for info in section.get("Information", []):
                        if info.get("Name") == "Pictogram(s)":
                            for item in info.get("Value", {}).get("StringWithMarkup", []):
                                for markup in item.get("Markup", []):
                                    if "Extra" in markup:
                                        pictograms.add(markup["Extra"])

            sections = data.get("Record", {}).get("Section", [])
            extract_info(sections)
            return list(pictograms)
        except Exception as err:
            print_log(1, f"API Issue. {err}.")



class LabelSheetManager:
    def __init__(self, font_size: int, img_size: int, additional_details: bool, font_choice: str) -> None:
        self.main_pdf = FPDF()
        self.add_sheet_page()
        self.execution_timer_start = time.perf_counter()

        self.pdf_x_index: float = 0.0   # Currently not in use...
        self.pdf_y_index: float = 0.0
        self.pdf_label_count: int = 0

        self.font_size: int = font_size
        self.img_size: int = img_size
        self.additional_details: bool = additional_details
        self.font_choice: str = font_choice

    def add_sheet_page(self) -> None:
        if self.main_pdf is None:
            print_log(1, "Attempted to access non-existant PDF sheet.")
            return
        self.main_pdf.add_page()

    def insert_label_cell(self, compound_name: str, compound_cas: str, compound_formula: str, compound_mw: float, compound_hazards: list[int]) -> None:
        if self.main_pdf is None:
            print_log(1, "Attempted to access non-existant PDF sheet.")
            return

        self.main_pdf.set_font(self.font_choice, size=self.font_size)
        line_height: float = max(3.5, self.font_size * 0.45)
        num_text_lines: int = 4 if self.additional_details else 2
        text_to_img_gap: float = 2.0
        label_bottom_padding: float = 5.0

        total_label_height: float = ((line_height * num_text_lines) + text_to_img_gap + self.img_size + label_bottom_padding)
        usable_page_height: float = self.main_pdf.h - self.main_pdf.t_margin - self.main_pdf.b_margin
        if self.pdf_label_count != 0 and (self.pdf_y_index + total_label_height) > usable_page_height:
            self.add_sheet_page()
            self.pdf_y_index = 0.0

        start_x: float = self.main_pdf.l_margin + self.pdf_x_index
        start_y: float = self.main_pdf.t_margin + self.pdf_y_index

        self.main_pdf.set_xy(start_x, start_y)
        self.main_pdf.cell(0, line_height,
            text=f"**{compound_name}** (CAS {compound_cas})",
            new_x="LMARGIN",
            new_y="NEXT",
            align="L",
            markdown=True,
        )
        self.main_pdf.set_x(start_x)
        self.main_pdf.cell(
            0,
            line_height,
            text=f"{compound_formula}, M.W. = {compound_mw} g/mol",
            new_x="LMARGIN",
            new_y="NEXT",
            align="L",
        )

        if self.additional_details:
            self.main_pdf.set_x(start_x)
            self.main_pdf.cell(
                0,
                line_height,
                text="Manufacturer:_____________    Date Received:_____________    Purity:__________",
                new_x="LMARGIN",
                new_y="NEXT",
                align="L",
            )
            self.main_pdf.set_x(start_x)
            self.main_pdf.cell(
                0,
                line_height,
                text="Storage Temp.:____________    Notes:_____________________________________",
                new_x="LMARGIN",
                new_y="NEXT",
                align="L",
            )

        img_y: float = self.main_pdf.get_y() + text_to_img_gap
        self.insert_label_images(compound_hazards, img_y)

        self.pdf_y_index += total_label_height
        self.pdf_label_count += 1


    def insert_label_images(self, compound_hazards: list[int], img_y: float) -> None:
        if self.main_pdf is None:
            print_log(1, "Attempted to access non-existant PDF sheet.")
            return

        start_x: float = self.main_pdf.l_margin + self.pdf_x_index
        img_gap: float = max(1.5, self.img_size * 0.1)

        for i, hazard_idx in enumerate(compound_hazards):
            x_pos: float = start_x + i * (self.img_size + img_gap)
            self.main_pdf.image(
                ghs_symbols[hazard_idx],
                x=x_pos,
                y=img_y,
                w=self.img_size,
                h=self.img_size,
            )


    def export_sheet(self, chosen_pdf_name: str) -> None:
        if self.main_pdf is None:
            print_log(1, "Attempted to access non-existant PDF sheet.")
            return
        export_file_name: str = chosen_pdf_name or f"{PDF_NAME}.pdf"
        self.main_pdf.output(f"{export_file_name}")

        export_time: float = time.perf_counter() - self.execution_timer_start
        print_log(0, f"PDF sheet was successfully exported in {export_time:.2f} seconds.")



class CLLEMain():
    def __init__(self) -> None:
        self.data_manager = CompoundDataFetcher()
        self.gui_manager = tk.Tk()

        self.setup_gui()
        self.gui_manager.iconbitmap("resources/app_icon_1.ico")
        set_gui_log_callback(self.append_log)

        self.pdf_img_size: int = GHS_IMG_DIMENSIONS
        self.pdf_font_size: int = PDF_FONT_SIZE
        self.pdf_additional_details: bool = LABEL_ADDITIONAL_DETAILS
        self.font_choice: str = SETTINGS_FONT_SELECTION[0]


    def setup_gui(self) -> None:
        self.gui_manager.title("ReubenTag")
        self.gui_manager.geometry("384x540")

        intro_text = f"{APP_NAME}\n"
        intro_label = tk.Label(
            self.gui_manager,
            text=intro_text,
            anchor="center",
            justify="center",
            fg="#ffffff",
            bg=GUI_BACKGROUND_COLOR,
            font=("Tahoma", 11, "bold"),
        )
        intro_label.pack(fill="x", padx=5, pady=5)

        self.input_section = ttk.Frame(self.gui_manager)
        self.input_section.pack(pady=(10, 0))

        self.compound_prompt = ttk.Label(self.input_section, text="Insert a compound name, formula, or other unique identifier.")
        self.compound_prompt.pack(anchor="w", pady=(0, 4))

        self.entry_frame = ttk.Frame(self.input_section)
        self.entry_frame.pack()

        self.compound_entry = ttk.Entry(self.entry_frame, width=36)
        self.compound_entry.pack(side=tk.LEFT, padx=(0, 5))

        self.add_btn = ttk.Button(self.entry_frame, text="Add", command=self.listbox_add_item)
        self.add_btn.pack(side=tk.LEFT)

        self.button_frame = ttk.Frame(self.gui_manager)
        self.button_frame.pack(pady=10)

        """self.select_btn = ttk.Button(self.button_frame, text="Select", command=self.listbox_get_selection)
        self.select_btn.pack(side=tk.LEFT, padx=5)"""

        self.delete_btn = ttk.Button(self.button_frame, text="Delete", command=self.listbox_delete_item)
        self.delete_btn.pack(side=tk.LEFT, padx=5)

        self.settings_btn = ttk.Button(self.button_frame, text="Settings", command=self.printing_settings_menu)
        self.settings_btn.pack(side=tk.LEFT, padx=5)

        self.list_frame = ttk.Frame(self.gui_manager)
        self.list_frame.pack(pady=(5, 10))

        self.chem_list_scrollbar = ttk.Scrollbar(
            self.list_frame, orient=tk.VERTICAL
        )
        self.chem_list_scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

        self.chem_list_box = tk.Listbox(
            self.list_frame,
            width=48,
            height=8,
            yscrollcommand=self.chem_list_scrollbar.set,
        )
        self.chem_list_box.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.chem_list_scrollbar.config(command=self.chem_list_box.yview)

        self.save_frame = ttk.Frame(self.gui_manager)
        self.save_frame.pack(pady=(5, 10))

        self.pdf_name_entry = ttk.Entry(self.save_frame, width=34)
        self.pdf_name_entry.pack(side=tk.LEFT, padx=(0, 5))
        self._set_pdf_path_display(f"{PDF_NAME}.pdf")

        self.save_btn = ttk.Button(self.save_frame, text="Save", command=self.complete_label_sheet)
        self.save_btn.pack(side=tk.LEFT)

        self.log_section = ttk.Frame(self.gui_manager)
        self.log_section.pack(pady=(5, 10))

        self.log_label = ttk.Label(self.log_section, text="Activity Log:")
        self.log_label.pack(anchor="w", pady=(0, 4))

        self.log_list_frame = ttk.Frame(self.log_section)
        self.log_list_frame.pack()

        self.log_scrollbar = ttk.Scrollbar(self.log_list_frame, orient=tk.VERTICAL)
        self.log_scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

        self.log_listbox = tk.Listbox(
            self.log_list_frame,
            width=48,
            height=6,
            yscrollcommand=self.log_scrollbar.set,
        )
        self.log_listbox.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.log_scrollbar.config(command=self.log_listbox.yview)

        footer_text = f"Made by {APP_AUTHOR}  |  {APP_LAST_UPDATED}, v{APP_VERSION}"
        footer_label = tk.Label(
            self.gui_manager,
            text=footer_text,
            anchor="center",
            justify="center",
            fg="#ffffff",
            bg=GUI_BACKGROUND_COLOR,
            font=("Tahoma", 9, "bold"),
        )
        footer_label.pack(side=tk.BOTTOM, fill="x", padx=5, pady=5)


    def append_log(self, formatted_message: str) -> None:
        self.log_listbox.insert(tk.END, formatted_message)
        self.log_listbox.see(tk.END)
        self.gui_manager.update_idletasks()


    def _set_pdf_path_display(self, path: str) -> None:
        self.pdf_name_entry.config(state="normal")
        self.pdf_name_entry.delete(0, tk.END)
        self.pdf_name_entry.insert(0, path)


    def complete_label_sheet(self) -> None:
        compounds = list(self.chem_list_box.get(0, tk.END))
        if not compounds:
            print_log(2, "No compounds in list to export.")
            return

        current_path = self.pdf_name_entry.get().strip() or f"{PDF_NAME}.pdf"
        selected_path = filedialog.asksaveasfilename(
            parent=self.gui_manager,
            title="Save Chemical Label Sheet",
            initialfile=current_path,
            defaultextension=".pdf",
            filetypes=[("PDF files", "*.pdf"), ("All files", "*.*")],
        )
        if not selected_path:
            print_log(0, "PDF save cancelled.")
            return

        if not selected_path.lower().endswith(".pdf"):
            selected_path = f"{selected_path}.pdf"

        self._set_pdf_path_display(selected_path)
        self.label_manager = LabelSheetManager(self.pdf_font_size, self.pdf_img_size, self.pdf_additional_details, self.font_choice)

        for compound_name in compounds:
            self.submit_compound(compound_name)
        self.label_manager.export_sheet(selected_path)


    def submit_compound(self, compound_name: str) -> None:
        if compound_name is None:
            print_log(1, "Invalid compound name passed.")
            return
        fetch_result = self.data_manager.get_compound_data(compound_name)
        if fetch_result is None:
            print_log(1, f"Aborting label creation for [{compound_name}].")
            return

        compound_gen_data, compound_hazard_data = fetch_result
        formatted_compound_hazards: list[int] = format_ghs_list(compound_hazard_data)
        if formatted_compound_hazards is None:
            return

        self.label_manager.insert_label_cell(compound_gen_data[0], compound_gen_data[1], compound_gen_data[2], compound_gen_data[3], formatted_compound_hazards)
        print_log(0, f"Added [{compound_name}] to label sheet.")


    """def listbox_get_selection(self) -> None:
        selected_indices = self.chem_list_box.curselection()
        if selected_indices:
            selected_item = self.chem_list_box.get(selected_indices[0])"""


    def listbox_add_item(self) -> None:
        formatted_items = process_id_list(self.compound_entry.get())#self.compound_entry.get().strip()
        if formatted_items is None: return
        for item in formatted_items:
            self.chem_list_box.insert(tk.END, item)
            self.compound_entry.delete(0, tk.END)


    def listbox_delete_item(self) -> None:
        selected_indices = self.chem_list_box.curselection()
        if selected_indices:
            removed_item = self.chem_list_box.get(selected_indices[0])
            self.chem_list_box.delete(selected_indices[0])


    def printing_settings_menu(self) -> None:
        global PDF_FONT_SIZE, GHS_IMG_DIMENSIONS

        settings_window = tk.Toplevel(self.gui_manager)
        settings_window.title("Settings")
        settings_window.iconbitmap("resources/app_icon_1.ico")
        settings_window.geometry("280x400")

        header_text_blk = "Label Settings Menu"
        header_text_blk = tk.Label(
            settings_window,
            text=header_text_blk,
            anchor="center",
            justify="center",
            fg="#ffffff",
            bg=GUI_BACKGROUND_COLOR,
            font=("Tahoma", 9, "bold"),
        )
        header_text_blk.pack(side=tk.TOP, fill="x", padx=5, pady=0)

        font_size_var = tk.IntVar(value=getattr(self, "font_size_setting", PDF_FONT_SIZE))
        font_size_label = ttk.Label(settings_window, text=f"Font Size:")
        font_size_label.pack(pady=(12, 0))

        font_size_slider = tk.Scale(
            settings_window,
            from_=SETTINGS_MIN_FONT_SIZE,
            to=SETTINGS_MAX_FONT_SIZE,
            orient=tk.HORIZONTAL,
            length=200,
            resolution=1,
            variable=font_size_var,
        )
        font_size_slider.pack(pady=(0, 10))

        img_size_var = tk.IntVar(value=getattr(self, "ghs_img_size_setting", GHS_IMG_DIMENSIONS))
        img_size_label = ttk.Label(settings_window, text=f"Image Size:")
        img_size_label.pack(pady=(4, 0))

        img_size_slider = tk.Scale(
            settings_window,
            from_=SETTINGS_MIN_IMG_SIZE,
            to=SETTINGS_MAX_IMG_SIZE,
            orient=tk.HORIZONTAL,
            length=200,
            resolution=1,
            variable=img_size_var,
        )
        img_size_slider.pack(pady=(0, 12))

        img_size_label = ttk.Label(settings_window, text=f"Font Selection:")
        img_size_label.pack(pady=(4, 0))

        font_combo_box = ttk.Combobox(settings_window, values=SETTINGS_FONT_SELECTION, state="readonly")
        font_combo_box.set(SETTINGS_FONT_SELECTION[0])
        font_combo_box.pack(pady=(0, 12))

        additional_details_var = tk.BooleanVar(value=getattr(self, "additional_label_details", False))
        details_header_label = ttk.Label(settings_window, text="Additional Labeling Parameters")
        details_header_label.pack(pady=(4, 2))

        additional_details_cb = ttk.Checkbutton(
            settings_window,
            text="Include Written Segments",
            variable=additional_details_var,
        )
        additional_details_cb.pack(pady=(0, 0))

        def apply_settings() -> None:
            self.pdf_img_size = int(img_size_var.get())
            self.pdf_font_size = int(font_size_var.get())
            self.pdf_additional_details = bool(additional_details_var.get())
            self.font_choice = str(font_combo_box.get())

            print_log(0, f"Font Size -> {self.pdf_font_size}; Image -> {self.pdf_img_size}; Details -> {self.pdf_additional_details}; Font Choice -> {self.font_choice}")
            settings_window.destroy()
        ttk.Button(settings_window, text="Apply", command=apply_settings).pack(pady=(4, 8))

        stylistic_footer_text_blk = " "
        stylistic_footer_text_blk = tk.Label(
            settings_window,
            text=stylistic_footer_text_blk,
            anchor="center",
            justify="center",
            fg="#ffffff",
            bg=GUI_BACKGROUND_COLOR,
            font=("Tahoma", 9, "bold"),
        )
        stylistic_footer_text_blk.pack(side=tk.BOTTOM, fill="x", padx=5, pady=5)




if __name__ == "__main__":
    main_manager = CLLEMain()
    main_manager.gui_manager.mainloop()
