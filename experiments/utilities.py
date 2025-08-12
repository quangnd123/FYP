import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def find_closest_element_index(array, value):
    return np.abs(array - value).argmin()


def get_i_percentile_model(i, group, models):
    # dim: num_models x days
    group_model = models[:, :, group]

    # dim: num_models
    max_population_in_group_model = np.max(group_model, axis=1)

    i_percentile_value = np.percentile(max_population_in_group_model, i)

    i_percentile_index = find_closest_element_index(
        max_population_in_group_model, i_percentile_value)

    # dim: days x 4
    return models[i_percentile_index]


def plot_SEIR_disease_spreading_1_model_with_percentiles(i_initial, percentiles, list_SEIR, group, t_incubation, t_recovery, infect_const):
    # dim: num_models x days x 4
    array_SEIR = np.array(list_SEIR)

    groups = ["susceptible", "exposed", "infectious", "recovered"]
    time_axis = list(range(array_SEIR.shape[1]))

    for q in percentiles:
        plt.plot(time_axis, get_i_percentile_model(i=q, group=group, models=array_SEIR)[:, group],
                 color='red', alpha=0.5, linewidth=1)

    # Customize the plot as needed
    # Creating a custom legend with specific line colors
    legend_elements = [
        plt.Line2D([0], [0], color='red', label='Heterogeneous'),
    ]

    plt.legend(handles=legend_elements)
    plt.xlabel('Time(days)')
    plt.ylabel("Number of {}".format(groups[group]))
    plt.title("i_initial={}, t_incubation={} days, t_recovery={} days, infect_const={}".format(i_initial,
                                                                                               t_incubation, t_recovery, infect_const))
    plt.show()


def plot_SEIR_disease_spreading_3_models_with_percentiles(percentiles, list_homogeneous_SEIR, list_heterogeneous_SEIR, list_empirical_SEIR, group, t_incubation, t_recovery, infect_const):
    # dim: num_models x days x 4
    array_homogeneous_SEIR = np.array(list_homogeneous_SEIR)
    array_heterogeneous_SEIR = np.array(list_heterogeneous_SEIR)
    array_empirical_SEIR = np.array(list_empirical_SEIR)

    groups = ["susceptible", "exposed", "infectious", "recovered"]
    time_axis = list(range(array_homogeneous_SEIR.shape[1]))

    for q in percentiles:
        plt.plot(time_axis, get_i_percentile_model(i=q, group=group, models=array_homogeneous_SEIR)[:, group],
                 color='green', alpha=0.5, linewidth=1)
        plt.plot(time_axis, get_i_percentile_model(i=q, group=group, models=array_heterogeneous_SEIR)[:, group],
                 color='red', alpha=0.5, linewidth=1)
        plt.plot(time_axis, get_i_percentile_model(i=q, group=group, models=array_empirical_SEIR)[:, group],
                 color='black', alpha=0.5, linewidth=1)

    # Customize the plot as needed
    # Creating a custom legend with specific line colors
    legend_elements = [
        plt.Line2D([0], [0], color='green', label='Homogeneous'),
        plt.Line2D([0], [0], color='red', label='Heterogeneous'),
        plt.Line2D([0], [0], color='black', label='Empirical')
    ]

    plt.legend(handles=legend_elements)
    plt.xlabel('Time(days)')
    plt.ylabel("Number of {}".format(groups[group]))
    plt.title("t_incubation={} days, t_recovery={} days, infect_const={}".format(
        t_incubation, t_recovery, infect_const))

    # if group == 3:  # recovered
    #     plt.xlim(0, 60)
    #     plt.ylim(0, 400)
    # elif group == 2:  # infectious
    #     plt.xlim(0, 60)
    #     plt.ylim(0, 100)

    # Show the plot
    plt.show()


def plot_SEIR(ax, q, model, type):
    ax.plot(model[:, 0])
    ax.plot(model[:, 1])
    ax.plot(model[:, 2])
    ax.plot(model[:, 3])
    ax.set_title("{}th, {}".format(q, type))
    return


def plot_SEIR_with_percentiles(percentiles, group, list_homogeneous_SEIR, list_heterogeneous_SEIR, list_empirical_SEIR, t_incubation, t_recovery, infect_const):
    # dim: num_models x days x 4
    array_homogeneous_SEIR = np.array(list_homogeneous_SEIR)
    array_heterogeneous_SEIR = np.array(list_heterogeneous_SEIR)
    array_empirical_SEIR = np.array(list_empirical_SEIR)

    percentiles_size = len(percentiles)

    fig, axs = plt.subplots(percentiles_size, 3, sharex=True, sharey=True)

    for idx, q in enumerate(percentiles):
        homogeneous_SEIR_model = get_i_percentile_model(
            i=q, group=group, models=np.array(array_homogeneous_SEIR))
        heterogeneous_SEIR_model = get_i_percentile_model(
            i=q, group=group, models=np.array(array_heterogeneous_SEIR))
        empirical_SEIR_model = get_i_percentile_model(
            i=q, group=group, models=np.array(array_empirical_SEIR))

        plot_SEIR(ax=axs[idx, 0], q=q,
                  model=homogeneous_SEIR_model, type="homogeneous")

        plot_SEIR(ax=axs[idx, 1], q=q,
                  model=heterogeneous_SEIR_model, type="heterogenous")

        plot_SEIR(ax=axs[idx, 2], q=q,
                  model=empirical_SEIR_model, type="empirical")

    # Create custom legend handles
    legend_handles = [Line2D([0], [0], color='blue', label='S'),
                      Line2D([0], [0], color='orange', label='E'),
                      Line2D([0], [0], color='green', label='I'),
                      Line2D([0], [0], color='red', label='R')]

    # Add a common legend to the last subplot
    fig.legend(handles=legend_handles,
               loc='upper left', bbox_to_anchor=(1, 1))
    # Set common labels
    plt.suptitle("t_incubation = {} days, t_recovery = {} days, infect_const = {}".format(
        t_incubation, t_recovery, infect_const))
    fig.supxlabel('Time(days)')
    fig.supylabel('Number of people')
    plt.tight_layout()
    plt.show()
    return
