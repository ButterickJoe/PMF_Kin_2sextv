
"""
Created on Tue Jul  2 11:40:53 2024
@author: Joe Strummer 1979
"""
import random
import numpy as np
import pandas as pd
from pathlib import Path

# Data Loading
# Assuming these files exist in a 'data' subfolder relative to this file
mod_path = Path(__file__).parent
fert_females = pd.read_csv(mod_path / 'data/Simulation_data/f_fert_dat.csv')
fert_males = pd.read_csv(mod_path / 'data/Simulation_data/m_fert_dat.csv')
mort_females = pd.read_csv(mod_path / 'data/Simulation_data/f_mort_dat.csv')
mort_males = pd.read_csv(mod_path / 'data/f_mort_dat.csv') # Note: original used f_mort for males too
fv1 = pd.read_csv(mod_path / 'data/Simulation_data/f_ps_dat.csv')
mv1 = pd.read_csv(mod_path / 'data/Simulation_data/m_ps_dat.csv')

class pop_member(object):
    def __init__(self, **kwargs):
        # Default values
        self.year = kwargs.get("year", 1940)
        self.ID = kwargs.get("ID", "NA")
        self.mother_ID = kwargs.get("mother_ID", "NA")
        self.father_ID = kwargs.get("father_ID", "NA")
        self.married = kwargs.get("married", "False")
        self.sex = kwargs.get("sex", random.choices(["Male", "Female"], weights=[0.51, 0.49], k=1)[0])
        self.partner_ID = kwargs.get("partner_ID", "False")
        self.alive = kwargs.get("alive", 1)
        self.kin_network = pd.DataFrame() # Initialize as empty DataFrame

        # Initial Age Assignment if not provided
        if "age" in kwargs:
            self.age = kwargs["age"]
        else:
            ps_f = fv1[fv1["year"] == self.year]
            ps_m = mv1[mv1["year"] == self.year]
            if self.sex == "Male":
                self.age = random.choices(range(0, 101), weights=np.array(ps_m.ps).flatten())[0]
            else:
                self.age = random.choices(range(0, 101), weights=np.array(ps_f.ps).flatten())[0]

        # Set Rates
        self._update_rates()

    def _update_rates(self):
        """Internal helper to refresh fert/mort based on current age/year"""
        if self.age > 100:
            self.fert = 0
            self.mort = 1
        else:
            if self.sex == "Female":
                m_row = mort_females.loc[(mort_females["year"] == self.year) & (mort_females["age"] == self.age)]
                f_row = fert_females.loc[(fert_females["year"] == self.year) & (fert_females["age"] == self.age)]
                self.mort = 1 - m_row.mort.iloc[0] if not m_row.empty else 1
                self.fert = f_row.fert.iloc[0] if not f_row.empty else 0
            else:
                m_row = mort_males.loc[(mort_males["year"] == self.year) & (mort_males["age"] == self.age)]
                f_row = fert_males.loc[(fert_males["year"] == self.year) & (fert_males["age"] == self.age)]
                self.mort = 1 - m_row.mort.iloc[0] if not m_row.empty else 1
                self.fert = f_row.fert.iloc[0] if not f_row.empty else 0

    def advance_age_time(self):
        self.age += 1
        self.year += 1
        self._update_rates()

    def die(self):
        # self.mort is technically survival probability based on your logic 1-mort
        prob_die = np.random.binomial(1, self.mort)
        self.alive = 0 if prob_die == 1 else 1

    def extract_kin(self, time, population):
        pop_dict = {i.ID: i for i in population}
        
        results = []
        focal_info = [self.age, self.sex, self.alive, self.ID]

        # 1. Parents
        for relation, p_id in [("Mother", self.mother_ID), ("Daddy", self.father_ID)]:
            parent = pop_dict.get(p_id)
            if parent:
                results.append([time, relation, parent.ID, parent.alive, parent.age, parent.sex] + focal_info)
            else:
                results.append([time, relation, "dead ID", 0, "NA", "NA"] + focal_info)

        # 2. Offspring
        offspring = [i for i in population if i.mother_ID == self.ID or i.father_ID == self.ID]
        if offspring:
            for child in offspring:
                results.append([time, "Offspring", child.ID, child.alive, child.age, child.sex] + focal_info)
        else:
            results.append([time, "Offspring", "NA", 0, "NA", "NA"] + focal_info)

        # 3. Siblings 
        if self.mother_ID != "NA":
            sibs = [i for i in population if i.mother_ID == self.mother_ID and i.ID != self.ID]
            older = [i for i in sibs if i.age > self.age]
            younger = [i for i in sibs if i.age < self.age]
            
            if older:
                for s in older:
                    results.append([time, "Older siblings", s.ID, s.alive, s.age, s.sex] + focal_info)
            else:
                results.append([time, "Older siblings", "NA", 0, "NA", "NA"] + focal_info)

            if younger:
                for s in younger:
                    results.append([time, "Younger siblings", s.ID, s.alive, s.age, s.sex] + focal_info)
            else:
                results.append([time, "Younger siblings", "NA", 0, "NA", "NA"] + focal_info)

        self.kin_network = pd.DataFrame(results, columns=['Year', 'Kin', 'Kin ID', 'Alive', 'Age Kin', 'Sex Kin', 'Age Focal', 'Sex Focal', 'Alive Focal', 'Focal ID'])
        return self.kin_network

def sex(parents, maxID, ratio, year): 
    baby = pop_member(age=0, year=year, ID=maxID, sex=random.choices(["Male", "Female"], weights=[ratio, (1-ratio)], k=1)[0])
    # Identify mother and father from parents list
    if parents[0].sex == "Female":
        baby.mother_ID, baby.father_ID = parents[0].ID, parents[1].ID
    else:
        baby.mother_ID, baby.father_ID = parents[1].ID, parents[0].ID
    return baby