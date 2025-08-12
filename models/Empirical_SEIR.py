from collections import defaultdict
import random
import pandas as pd
import math


class EmpiricalSEIR():
    def __init__(self, df: pd.DataFrame, s_initial: set, i_initial: set, infect_const: float, infect_function: str, t_incubation: float, t_recovery: float, t_immune_waning: float):
        self.df = df

        self.susceptible_population = s_initial.copy()
        self.exposed_population = set()
        self.infectious_population = i_initial.copy()
        self.recovered_population = set()

        # SEIR at each time step
        self.SEIR_population = {0: [self.susceptible_population.copy(), self.exposed_population.copy(
        ), self.infectious_population.copy(), self.recovered_population.copy()]}

        # infect probability depends on infect const and contact duration
        self.infect_const = infect_const
        self.infect_function = infect_function

        # Exposed -> Infectious after t_incubation
        self.t_incubation = t_incubation
        # Infectious -> Recovered after t_recovery
        self.t_recovery = t_recovery
        # Recovered -> Suceptible after t_immune_waning
        self.t_immune_waning = t_immune_waning

        # incubation starting time point of each person
        self.incubation_start_moment = defaultdict(int)
        # recovery starting time point of each person
        self.recovery_start_moment = defaultdict(int)
        # losing immunity starting time point of each person
        self.immune_waning_start_moment = defaultdict(int)

        # all people's id
        self.ids = s_initial.union(i_initial)

        self.epidemic_spreading()

    def calculate_infect_probability(self, contact_duration: float) -> float:
        """The probability of infection between 2 individuals after contact_duration, given their total_contact_duration_in_the_same_timestep """
        if contact_duration <= 0:
            return 0

        if self.infect_function == "const":
            infect_probability = self.infect_const
        elif self.infect_function == "log":
            infect_probability = self.infect_const * math.log(contact_duration)
        elif self.infect_function == "linear":
            infect_probability = self.infect_const*contact_duration
        elif self.infect_function == "quadratic":
            infect_probability = self.infect_const*(contact_duration**2)
        elif self.infect_function == "cube":
            infect_probability = self.infect_const*(contact_duration**3)
        else:
            raise Exception("invalid infect function")
        return min(infect_probability, 1)

    def exposed_to_infectious_moment(self, id) -> float:
        return self.t_incubation + self.incubation_start_moment[id]

    def infectious_to_recovered_moment(self, id) -> float:
        return self.t_recovery + self.recovery_start_moment[id]

    def recovered_to_susceptible_moment(self, id) -> float:
        return self.t_immune_waning + self.immune_waning_start_moment[id]

    def susceptible_to_exposed(self, id, moment):
        self.incubation_start_moment[id] = moment
        self.susceptible_population.discard(id)
        self.exposed_population.add(id)

    def exposed_to_infectious(self, id, moment):
        self.recovery_start_moment[id] = moment
        self.exposed_population.discard(id)
        self.infectious_population.add(id)

    def infectious_to_recovered(self, id, moment):
        self.immune_waning_start_moment[id] = moment
        self.infectious_population.discard(id)
        self.recovered_population.add(id)

    def recovered_to_susceptible(self, id):
        self.recovered_population.discard(id)
        self.susceptible_population.add(id)

    def Susceptible_and_Exposed_interaction(self, contact_end_moment, id_1, id_2):
        # id_1: Susceptible and id_2: Exposed

        t = self.exposed_to_infectious_moment(id_2)
        if t <= contact_end_moment:
            self.exposed_to_infectious(id=id_2, moment=t)
            if random.random() <= self.calculate_infect_probability(contact_end_moment-t):
                self.susceptible_to_exposed(
                    id=id_1, moment=contact_end_moment)

    def Susceptible_and_Infectious_interaction(self, contact_start_moment, contact_end_moment, id_1, id_2):
        # id_1: Susceptible and id_2: Infectious

        t = self.infectious_to_recovered_moment(id=id_2)
        if t <= contact_end_moment:
            self.infectious_to_recovered(id=id_2, moment=t)

        last_contact_moment_during_interval = max(
            contact_start_moment, min(t, contact_end_moment))
        if random.random() <= self.calculate_infect_probability(last_contact_moment_during_interval-contact_start_moment):
            self.susceptible_to_exposed(
                id=id_1, moment=last_contact_moment_during_interval)

    def Exposed_and_Recovered_interation(self, contact_end_moment, id_1, id_2):
        # id_1: Exposed and id_2: Recovered
        t1 = self.exposed_to_infectious_moment(id=id_1)
        t2 = self.recovered_to_susceptible_moment(id=id_2)

        if t1 <= contact_end_moment:
            self.exposed_to_infectious(id=id_1, moment=t1)
        if t2 <= contact_end_moment:
            self.recovered_to_susceptible(id=id_2)

        if max(t1, t2) <= contact_end_moment:
            if random.random() <= self.calculate_infect_probability(contact_end_moment-max(t1, t2)):
                self.susceptible_to_exposed(id=id_2, moment=contact_end_moment)

    def Infectious_and_Recovered_interaction(self, contact_end_moment, id_1, id_2):
        # id_1: Infectious and id_2: Recovered
        t1 = self.infectious_to_recovered_moment(id=id_1)
        t2 = self.recovered_to_susceptible_moment(id=id_2)

        if t1 <= contact_end_moment:
            self.infectious_to_recovered(id=id_1, moment=t1)
        if t2 <= contact_end_moment:
            self.recovered_to_susceptible(id=id_2)

        if t2 <= min(t1, contact_end_moment):
            if random.random() <= self.calculate_infect_probability(min(t1, contact_end_moment) - t2):
                self.susceptible_to_exposed(id=id_2, moment=min(
                    t1, contact_end_moment))

    def epidemic_spreading(self):
        df = self.df
        for end_moment, contacts_df in df.groupby('end_moment'):
            processed_ids = set()
            susceptible_population = self.susceptible_population.copy()
            exposed_population = self.exposed_population.copy()
            infectious_population = self.infectious_population.copy()
            recovered_population = self.recovered_population.copy()

            for _, contact in contacts_df.iterrows():
                processed_ids.add(contact["id_1"])
                processed_ids.add(contact["id_2"])
                if contact["id_1"] in susceptible_population and contact["id_2"] in exposed_population:
                    self.Susceptible_and_Exposed_interaction(
                        contact_end_moment=end_moment, id_1=contact["id_1"], id_2=contact["id_2"])
                elif contact["id_2"] in susceptible_population and contact["id_1"] in exposed_population:
                    self.Susceptible_and_Exposed_interaction(
                        contact_end_moment=end_moment, id_1=contact["id_2"], id_2=contact["id_1"])
                elif contact["id_1"] in susceptible_population and contact["id_2"] in infectious_population:
                    self.Susceptible_and_Infectious_interaction(
                        contact_start_moment=contact["start_moment"], contact_end_moment=end_moment, id_1=contact["id_1"], id_2=contact["id_2"])
                elif contact["id_2"] in susceptible_population and contact["id_1"] in infectious_population:
                    self.Susceptible_and_Infectious_interaction(
                        contact_start_moment=contact["start_moment"], contact_end_moment=end_moment, id_1=contact["id_2"], id_2=contact["id_1"])
                elif contact["id_1"] in exposed_population and contact["id_2"] in recovered_population:
                    self.Exposed_and_Recovered_interation(
                        contact_end_moment=end_moment, id_1=contact["id_1"], id_2=contact["id_2"])
                elif contact["id_2"] in exposed_population and contact["id_1"] in recovered_population:
                    self.Exposed_and_Recovered_interation(
                        contact_end_moment=end_moment, id_1=contact["id_2"], id_2=contact["id_1"])
                elif contact["id_1"] in infectious_population and contact["id_2"] in recovered_population:
                    self.Infectious_and_Recovered_interaction(
                        contact_end_moment=end_moment, id_1=contact["id_1"], id_2=contact["id_2"])
                elif contact["id_2"] in infectious_population and contact["id_1"] in recovered_population:
                    self.Infectious_and_Recovered_interaction(
                        contact_end_moment=end_moment, id_1=contact["id_2"], id_2=contact["id_1"])
                else:
                    processed_ids.remove(contact["id_1"])
                    processed_ids.remove(contact["id_2"])

            # update other people's status
            for id in self.ids:
                if id not in processed_ids:
                    if id in exposed_population:
                        t = self.exposed_to_infectious_moment(id)
                        if t <= end_moment:
                            self.exposed_to_infectious(id=id, moment=t)
                    elif id in infectious_population:
                        t = self.infectious_to_recovered_moment(id)
                        if t <= end_moment:
                            self.infectious_to_recovered(id=id, moment=t)
                    elif id in recovered_population:
                        t = self.recovered_to_susceptible_moment(id)
                        if t <= end_moment:
                            self.recovered_to_susceptible(id=id)
                    else:
                        pass

            self.SEIR_population[end_moment] = [self.susceptible_population.copy(
            ), self.exposed_population.copy(), self.infectious_population.copy(), self.recovered_population.copy()]

        return

    def get_num_SEIR(self):
        # dim: moments x 4
        # the number people of each group S, E, I , R over time
        return [[len(s) for s in SEIR_t] for end_time, SEIR_t in self.SEIR_population.items()]
