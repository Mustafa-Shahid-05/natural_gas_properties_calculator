"""
Main UI controller for the Natural Gas Properties Calculator.

Features:
- Gas mixture composition input
- Pseudo-critical property estimation
- Z-factor calculation using multiple correlations
- Gas density estimation

Author: Mustafa Shahid
"""

import sys
from PyQt5.QtCore import Qt,pyqtSignal
from PyQt5.QtWidgets import QApplication , QMainWindow , QTableWidgetItem
from PyQt5.uic import loadUi
from NaturalGazProperties import CriticalProperties , zFactor


class AddWindow (QMainWindow):
    
    Component_added = pyqtSignal(list)
    
    def __init__(self): 
        super().__init__()
        loadUi("addUi.ui",self)
        self.confirmBtn.clicked.connect(self.confirm)
    
    
        
    def confirm (self):
        
        self.Component = self.NameInput.text()
        self.y  = self. yInput.text()
        self.Pc = self.PcInput.text()
        self.Tc = self.TcInput.text()
        self.M  = self. Minput.text()
        
        # send signal 
        self.Component_added.emit([self.Component , self.y , self.Pc , self.Tc , self.M])
        
        self.close()




class MainWindow(QMainWindow): 
    def __init__(self): 
        super().__init__()
        loadUi("mainUi.ui",self)
        self.addWindow = AddWindow()
        
        self.setWindowTitle("Natural Gas Properties Calculator")
        
        self.compositionTable.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)

        # Add a component
        self.addBtn.clicked.connect(self.addWindow.show)
        
        # receive signal 
        self.addWindow.Component_added.connect(self.add_component_to_table)
        
        # remove a component 
        
        self.removeBtn.clicked.connect(self.delete_selected_row)
        
        # calculate 
        
        self.calcBtn.clicked.connect(self.calculate_properties)
        
        
        
        
        
    # Adding Function
    def add_component_to_table(self, component):

        row_to_use = None
        
        # find first empty row
        for row in range(self.compositionTable.rowCount()):
            item = self.compositionTable.item(row, 0)
            if item is None or item.text().strip() == "":
                row_to_use = row
                break
        
        # if no empty row → add new row
        if row_to_use is None:
            row_to_use = self.compositionTable.rowCount()
            self.compositionTable.insertRow(row_to_use)
        
        # fill the row
        for col, value in enumerate(component):
            item = QTableWidgetItem(value)
            item.setTextAlignment(Qt.AlignCenter)
            self.compositionTable.setItem(row_to_use, col, item)
            
            
        self.update_row_numbers()
    
    # Deleting a row         
    def delete_selected_row (self):
        row = self.compositionTable.currentRow()
        
        if row >= 0 : #  a row is selected 
            self.compositionTable.removeRow(row)
            self.update_row_numbers()
    
    # Updating Row nunmbers
    def update_row_numbers(self):
        for row in range(self.compositionTable.rowCount()):
            self.compositionTable.setVerticalHeaderItem( row, QTableWidgetItem(str(row + 1)))
            
    # Calculating ("Brain")
    def calculate_properties (self): 
        composition = {}
        def to_float (x): 
            if x == "" : return 0 
            else :       return float (x)
            
        row_to_use = None
        
        # find first empty row
        for row in range(self.compositionTable.rowCount()):
            item = self.compositionTable.item(row, 0)
            if item is None or item.text().strip() == "":
                row_to_use = row
                break
        
        # if no empty row → add new row
        if row_to_use is None:
            row_to_use = self.compositionTable.rowCount()
            
            
            
        for row in range (row_to_use): 
            item = self.compositionTable.item(row,0)
            if item is None:
                continue
            name = item.text()
            y    = to_float(self.compositionTable.item (row,1).text())
            Pc   = to_float(self.compositionTable.item (row,2).text())
            Tc   = to_float(self.compositionTable.item (row,3).text())
            M    = to_float(self.compositionTable.item (row,4).text())
            
            composition[name] = {"y":y , "Pc":Pc , "Tc":Tc , "M" : M}
            
        critical_dict = {"Standing":               lambda: CriticalProperties(composition).Standing()                ,
                         "Sutton":                 lambda: CriticalProperties(composition).Sutton()                  , 
                         "Wichert Aziz":           lambda: CriticalProperties(composition).WichertAziz()             ,
                         "Carr Kobayashi Burrows": lambda: CriticalProperties(composition).Carr_kobayashi_Burrows()  ,
                         "Elsharkawy":             lambda: CriticalProperties(composition).Elsharkawy()              , 
                             }
        correction_selected = self.CriticalComboBox.currentText()
        Ppc , Tpc = critical_dict[correction_selected]()
        P = to_float(self.Pinput.text())
        T = to_float(self.Tinput.text())
        Ppr , Tpr = P/Ppc , T/Tpc
            
        z_dict = {"PapayJ":              lambda: zFactor(Ppr, Tpr).papayJ()            ,
                  "Hall Yarbough":       lambda: zFactor(Ppr, Tpr).hallYarbough()      ,
                  "Dranchuk Abu Kassem": lambda: zFactor(Ppr, Tpr).dranchukAbuKassem() ,
                      }
        correlation_selected = self.ZComboBox.currentText()
        z = z_dict[correlation_selected]()
        
        M = CriticalProperties(composition).Ma
        R = 10.7316  # psiaft3/lbmol*R
        
        rho = P*M/(z*R*T)
        
        gamma_g = CriticalProperties(composition).den
        
        self.output_box.append(f"Ppc = {Ppc:.2f} psi")
        self.output_box.append(f"Tpc = {Tpc:.2f} °R")
        self.output_box.append(f"Ma  = {M:.2f} lbm/lbm-mol")
        self.output_box.append(f"γ₉  = {gamma_g:.2f}")
        self.output_box.append(f"z   = {z:.4f}")
        self.output_box.append(f"ρ   = {rho:.4f} lbm/ft3")
        self.output_box.append("-----------------------------")
        

def window(): 
    app = QApplication(sys.argv)
    win = MainWindow()
    win.show()
    sys.exit(app.exec_())
    
if __name__ == "__main__":
    window()