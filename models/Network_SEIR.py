from Contact_Network_List import ContactNetworkList
from collections import defaultdict
import math
import random


class NetworkSEIR():
    def __init__(self, trajectory_network: ContactNetworkList, s_initial: set, i_initial: set, infect_const: float, infect_function: str, t_incubation: float, t_recovery: float, t_immune_waning: float, time_step: float):
        self.trajectory_network = trajectory_network
        # SEIR at each time step
        self.SEIR_population = [[s_initial, set(), i_initial, set()]]

        self.infect_const = infect_const
        self.infect_function = infect_function

        # timestep is the duration for a trajectory graph
        self.t_incubation = math.ceil(t_incubation/time_step)
        self.t_recovery = math.ceil(t_recovery/time_step)
        self.t_immune_waning = math.ceil(t_immune_waning/time_step)

        # incubation period of each person
        self.incubation_periods = defaultdict(int)
        # recovery period of each person
        self.recovery_periods = defaultdict(int)
        # immune waning period of each person
        self.immune_waning_periods = defaultdict(int)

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

    def epidemic_spreading(self):
        # see the algorithm in PechlivanogLou et al. 2022
        graphs = self.trajectory_network.get_trajectory_network()

        for index, graph in enumerate(graphs):
            S = self.SEIR_population[index][0]
            E = self.SEIR_population[index][1]
            I = self.SEIR_population[index][2]
            R = self.SEIR_population[index][3]

            next_S = S.copy()
            next_E = E.copy()
            next_I = I.copy()
            next_R = R.copy()

            for u in self.ids:
                if u in S:  # u is suspected
                    if not u in graph:
                        continue
                    for v in graph.neighbors(u):
                        if v in I:  # v is infected
                            # v does not infect u
                            if random.random() > self.calculate_infect_probability(graph[u][v]["weight"]):
                                continue

                            # incubation period of u begins
                            self.incubation_periods[u] = 0

                            if u in next_S:
                                next_S.remove(u)
                            next_E.add(u)
                elif u in E:  # u is exposed
                    self.incubation_periods[u] += 1
                    if self.incubation_periods[u] == self.t_incubation:
                        # recovery period of u begins
                        self.recovery_periods[u] = 0
                        next_E.remove(u)
                        next_I.add(u)
                elif u in I:  # u is infected
                    self.recovery_periods[u] += 1
                    if self.recovery_periods[u] == self.t_recovery:
                        self.immune_waning_periods[u] = 0
                        next_I.remove(u)
                        next_R.add(u)
                else:
                    self.immune_waning_periods[u] += 1
                    if self.immune_waning_periods[u] == self.t_immune_waning:
                        next_R.remove(u)
                        next_S.add(u)

            self.SEIR_population.append([next_S, next_E, next_I, next_R])
        return

    def get_num_SEIR(self):
        # dim: days x 4
        # the number people of each group S, E, I , R over time
        return [[len(s) for s in SEIR_t] for SEIR_t in self.SEIR_population]
