
"""
Created on Tue Jul 2 11:40:53 2024
@author: Joe Strummer 1979
"""
import numpy as np
import pandas as pd
import random
import csv
import os
import Individual_Class as boid

# Paramaamamamama
N = 1000 
Time_steps = 130
start_time = 60
n_sims = 100

# Paths
export_path = 'kinship1/'
#export_path2 = 'prospects/'

if not os.path.exists(export_path): os.makedirs(export_path)

for sim in range(1, n_sims + 1):
    population = []
    sim_year = 1940
    
    for i in range(1, N):
        population.append(boid.pop_member(ID=i, year=sim_year))
    
    max_ID = max([i.ID for i in population])
    Newborns = []

    for kk in range(0, Time_steps):
        current_year = sim_year + kk
        population_newborns = []
        
        # kin data outt
        if kk >= start_time:
            if kk == start_time:
                Newborns = [i for i in population if i.sex == "Female" and i.age == 0]
            
            filename = f"{export_path}Time{current_year}replication{sim}.csv"
            with open(filename, 'w', newline='') as csvfile:
                writer = csv.writer(csvfile)
                writer.writerow(['Year', 'Kin', 'Kin ID', 'Alive', 'Age Kin', 'Sex Kin', 
                                 'Age Focal', 'Sex Focal', 'Alive Focal', 'Focal ID'])
                for ss in Newborns:
                    if ss.alive == 1:
                        ss.extract_kin(current_year, population)
                        
                        if not ss.kin_network.empty:
                            writer.writerows(ss.kin_network.values)

        # repo
        already_bred = set()
        breeding_females = [i for i in population if i.sex == "Female" and i.alive == 1]
        
        for female in breeding_females:
            if female.ID in already_bred: continue
            
            baby_prob = np.random.poisson(female.fert, 1)[0]
            if baby_prob > 0:
                prospects = [i for i in population if i.sex == "Male" and i.fert > 0 and i.alive == 1 and i.ID not in already_bred]
                
                if prospects:
                    fert_weights = [i.fert for i in prospects]
                    male_partner = random.choices(prospects, weights=fert_weights)[0]
                    
                    already_bred.add(female.ID)
                    already_bred.add(male_partner.ID)
                    
                    for _ in range(baby_prob):
                        max_ID += 1
                        # Newborns created for next year's entry
                        baby = boid.sex([female, male_partner], max_ID, ratio=0.51, year=current_year + 1)
                        population_newborns.append(baby)

        # death
        for ss in population:
            ss.die()
        
        # Filter dead and age survivors
        population = [i for i in population if i.alive == 1 and i.age <= 100]
        for ss in population:
            ss.advance_age_time()
        
        # Add newborns (they already have year = current_year + 1 and age = 0)
        population.extend(population_newborns)
        
        #unique_ages = set(i.age for i in population)
        #print(f"Year: {current_year} | Pop: {len(population)} | Max Age: {max(unique_ages) if unique_ages else 0}")