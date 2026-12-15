#ifndef TRAJECTORIES_HH
#define TRAJECTORIES_HH

#include <iostream>
#include <string> //
#include <cstdlib> // std::exit(EXIT_FAILURE)

#include <chrono>
// #include <thread>
#include <filesystem>

#include <zlib.h>

#if HAVE_LIBAMIRA == 1
#include "io/amira.hh"
#endif

#include <yaml-cpp/yaml.h>

#include "model_setup.hh"
#include "ABM.cpp"

std::tuple<std::vector<std::vector<std::vector<double>>>, std::vector<std::vector<int>>> create_trajectories(int nbr_trajectories,
  const std::vector<std::vector<std::vector<int>>>& eventData,
  const std::vector<std::vector<std::vector<std::vector<double>>>>& facilityCoordinates_allCategories_all_days,
  const std::vector<std::unordered_map<int, int>>& facilityCoordinates_home_all_days,
  const std::vector<std::vector<std::vector<int>>>& facilityLabels_allCategories_all_days,
  int dt_inv, int step, int nr_day) {

  double dt = 1.0/dt_inv;

  std::vector<std::vector<std::vector<double>>> facilityCoordinates_allCategories = facilityCoordinates_allCategories_all_days.at(nr_day);
  std::unordered_map<int, int> facilityCoordinates_home = facilityCoordinates_home_all_days.at(nr_day);
  auto& dayData = eventData.at(nr_day); 
  std::vector<std::vector<int>> facilityLabels_allCategories_nr_day = facilityLabels_allCategories_all_days[nr_day];

  std::vector<std::vector<std::vector<double>>> trajectories(nbr_trajectories, std::vector<std::vector<double>>(2, std::vector<double>(2,-1.0))); 
  std::unordered_map<int, int> map_agent_id_idx_first_event_data;

  std::vector<std::vector<int>> trajectories_nr_state(nbr_trajectories, std::vector<int>(2,-1));

  int previous_person_id = -1;
  int previous_person_id_map_first_event = -1;
  bool added_extra_event = false;

  int corrected_step = step % dt_inv;
  int whole_day_in_seconds = 60*60*24;

  int timestep_in_seconds = 60*30*corrected_step;
  int next_timestep_in_seconds = 60*30*(corrected_step+1);
  if (dt_inv != 48) {  
    timestep_in_seconds = whole_day_in_seconds*dt*corrected_step;
    next_timestep_in_seconds = whole_day_in_seconds*dt*(corrected_step+1);
  } 

  bool last_event = false;
  bool event_of_last_agent = false;

  int last_agent_id = nbr_trajectories-1;
  std::cout << "last_agent_id " << last_agent_id << std::endl;

  int idx_initial_agents = 0;
  int state_nr;
  double x,y;
  int dayData_size = dayData.size();
  std::cout << "dayData_size " << dayData_size << std::endl;
  for (int i = 0; i < dayData_size; i++) { // iterate over event data
    const auto& row = dayData.at(i);
    int agent_id = row.at(2);

    if (i == dayData_size-1) {
      last_event = true;
    }

    if (agent_id > last_agent_id) {
        if (added_extra_event) { // make sure that extra event for previous agent was added before exiting loop
            break;
        }
        event_of_last_agent = true;
    }

    if (agent_id != previous_person_id_map_first_event) { // new agent
      map_agent_id_idx_first_event_data[agent_id] = i;
      previous_person_id_map_first_event = agent_id;
    }

    if (idx_initial_agents == nbr_trajectories) { 
      break;
    }

    while ((!event_of_last_agent) && (agent_id > idx_initial_agents)) { // do not skip agent without event data (always at home) 
      int skipping_agent_id = idx_initial_agents;
      if (trajectories[skipping_agent_id][0][0] < 0.0) { // no event added yet for this agent
        auto it = facilityCoordinates_home.find(skipping_agent_id);
        if (it == facilityCoordinates_home.end()) {
            std::cout << "[ERR] no home for agent " << skipping_agent_id << std::endl;
            std::exit(EXIT_FAILURE);
        }
        int facility_id_skipping_agent = it->second;
        
        x = facilityCoordinates_allCategories[0][facility_id_skipping_agent][0]; //category_id=0 => home
        y = facilityCoordinates_allCategories[0][facility_id_skipping_agent][1]; //category_id=0 => home

        state_nr = facilityLabels_allCategories_nr_day.at(0).at(facility_id_skipping_agent);
        trajectories[skipping_agent_id][0] = std::vector<double>{x, y}; 
        trajectories_nr_state[skipping_agent_id][0] = state_nr; //number of state in Germany

        trajectories[skipping_agent_id][1] = std::vector<double>{x, y}; 
        trajectories_nr_state[skipping_agent_id][1] = state_nr; //number of state in Germany
      }
      else if (trajectories[skipping_agent_id][1][0] < 0.0) { // final event not added
        int end_index_agent_id = map_agent_id_idx_first_event_data.at(skipping_agent_id); // first event of the day of skipping_agent_id
        int start_index_activity = i-1; // last event of skipping_agent_id

        int facility_id_start = dayData.at(start_index_activity).at(3);
        int category_id_start = dayData.at(start_index_activity).at(4);

        int facility_id_end = dayData.at(end_index_agent_id).at(3);
        int category_id_end = dayData.at(end_index_agent_id).at(4);

        if (dayData.at(start_index_activity).at(1) == 0) { // last event is activity start -> stays at same location
          x = facilityCoordinates_allCategories[category_id_start][facility_id_start][0]; 
          y = facilityCoordinates_allCategories[category_id_start][facility_id_start][1]; 
          state_nr = facilityLabels_allCategories_nr_day.at(category_id_start).at(facility_id_start);

          trajectories[skipping_agent_id][1] = std::vector<double>{x, y}; 
          trajectories_nr_state[skipping_agent_id][1] = state_nr; //number of state in Germany 
        }
        else if (facility_id_start == facility_id_end && category_id_start == category_id_end) { // same facility and category -> same location during the night
          x = facilityCoordinates_allCategories[category_id_end][facility_id_end][0]; 
          y = facilityCoordinates_allCategories[category_id_end][facility_id_end][1]; 
          state_nr = facilityLabels_allCategories_nr_day.at(category_id_end).at(facility_id_end);
          trajectories[skipping_agent_id][1] = std::vector<double>{x, y}; 
          trajectories_nr_state[skipping_agent_id][1] = state_nr; //number of state in Germany
        }
        else { // commuting: compute location of agent at next_timestep_in_seconds by interpolating between the two activities at index end_index_agent_id and start_index_activity
          const auto& facilities_end = facilityCoordinates_allCategories.at(category_id_end).at(facility_id_end);
          double x_end = facilities_end.at(0);
          double y_end = facilities_end.at(1);

          double x_start, y_start;
          if (category_id_start == -1) { 
            x_start = trajectories[skipping_agent_id][0][0];
            y_start = trajectories[skipping_agent_id][0][1];
          }
          else {
            const auto& facilities_start = facilityCoordinates_allCategories.at(category_id_start).at(facility_id_start);
            x_start = facilities_start.at(0);
            y_start = facilities_start.at(1);  
          }
          int t_end = dayData.at(end_index_agent_id).at(0);
          int t_start = dayData.at(start_index_activity).at(0);
          int t = next_timestep_in_seconds; 
          if (t_end <= t_start) { // agent is changing location during the night
            t_end += 24*60*60;
          }
          if (t < t_start) { // agent is changing location during the night
            t += 24*60*60;
          }

          x = x_start + ((x_end - x_start) * (t - t_start)) / (t_end - t_start); 
          y = y_start + ((y_end - y_start) * (t - t_start)) / (t_end - t_start);

          trajectories[skipping_agent_id][1] = std::vector<double>{x, y};

          int state_nr_start = facilityLabels_allCategories_nr_day.at(category_id_start).at(facility_id_start); // in which state did the agent start his/her journey?
          int state_nr_end = facilityLabels_allCategories_nr_day.at(category_id_end).at(facility_id_end); 
          state_nr = in_which_state(state_nr_start, state_nr_end, t_start, t_end, t);
          trajectories_nr_state[skipping_agent_id][1] = state_nr; //number of state in Germany
        }
      }
      added_extra_event = true;
      if (idx_initial_agents < nbr_trajectories - 1) {
        idx_initial_agents++; // idx_initial_agents < nbr_trajectories -> ok
      }
      else {
        break; // idx_initial_agents++ -> idx_initial_agents >= nbr_trajectories -> not ok! break!
      }
    }

    if (agent_id < idx_initial_agents) { // -> next agent!
      continue;
    }

    int time = row.at(0);
    int activity_type = row.at(1);
    int facility_id = row.at(3);
    int category_id = row.at(4);
    if ((!event_of_last_agent) && last_event && (previous_person_id != agent_id)) { //previous_person_id != agent_id means no initial event was added for this person (agent_id) because there is only one event for this person (agent_id)!
      x = facilityCoordinates_allCategories[category_id][facility_id][0]; 
      y = facilityCoordinates_allCategories[category_id][facility_id][1]; 
      state_nr = facilityLabels_allCategories_nr_day.at(category_id).at(facility_id);

      trajectories[agent_id][0] = std::vector<double>{x, y};
      trajectories_nr_state[agent_id][0] = state_nr; //number of state in Germany 

      trajectories[agent_id][1] = std::vector<double>{x, y}; 
      trajectories_nr_state[agent_id][1] = state_nr; //number of state in Germany 
      continue;
    }

    if ((last_event || ((previous_person_id != -1) && (previous_person_id != agent_id)))
        && !added_extra_event) { // new person but no final data was added to previous agent
      added_extra_event = true; 

      // add final event data for previous agent! back then, there was no event after next_timestep_in_seconds given, i.e., we need to get the first event of the day and compute the location of the agent at next_timestep_in_seconds 
      int end_index_agent_id = map_agent_id_idx_first_event_data.at(previous_person_id); // first event of the day of previous_person_id
      int start_index_activity = i-1; // last event of previous_person_id

      int facility_id_start = dayData.at(start_index_activity).at(3);
      int category_id_start = dayData.at(start_index_activity).at(4);

      int facility_id_end = dayData.at(end_index_agent_id).at(3);
      int category_id_end = dayData.at(end_index_agent_id).at(4);

      // commuting or not?
      if (dayData.at(start_index_activity).at(1) == 0) { // last event is activity start -> stays at same location
        x = facilityCoordinates_allCategories[category_id_start][facility_id_start][0]; 
        y = facilityCoordinates_allCategories[category_id_start][facility_id_start][1]; 
        state_nr = facilityLabels_allCategories_nr_day.at(category_id_start).at(facility_id_start);
        trajectories[previous_person_id][1] = std::vector<double>{x, y}; 
        trajectories_nr_state[previous_person_id][1] = state_nr; //number of state in Germany 
      }
      else if (facility_id_start == facility_id_end && category_id_start == category_id_end) { // same facility and category -> same location during the night        
        x = facilityCoordinates_allCategories[category_id_end][facility_id_end][0]; 
        y = facilityCoordinates_allCategories[category_id_end][facility_id_end][1]; 
        state_nr = facilityLabels_allCategories_nr_day.at(category_id_end).at(facility_id_end);
        trajectories[previous_person_id][1] = std::vector<double>{x, y}; 
        trajectories_nr_state[previous_person_id][1] = state_nr; //number of state in Germany
      }
      else { // commuting: compute location of agent at next_timestep_in_seconds by interpolating between the two activities at index end_index_agent_id and start_index_activity
        const auto& facilities_end = facilityCoordinates_allCategories.at(category_id_end).at(facility_id_end);
        double x_end = facilities_end.at(0);
        double y_end = facilities_end.at(1);

        double x_start, y_start;
        if (category_id_start == -1) { 
          x_start = trajectories[previous_person_id][0][0];
          y_start = trajectories[previous_person_id][0][1];
        }
        else {
          const auto& facilities_start = facilityCoordinates_allCategories.at(category_id_start).at(facility_id_start);
          x_start = facilities_start.at(0);
          y_start = facilities_start.at(1);  
        }
        int t_end = dayData.at(end_index_agent_id).at(0);
        int t_start = dayData.at(start_index_activity).at(0);
        int t = next_timestep_in_seconds; 
        if (t_end <= t_start) { // agent is changing location during the night
          t_end += 24*60*60;
        }
        if (t < t_start) { // agent is changing location during the night
          t += 24*60*60;
        }

        x = x_start + ((x_end - x_start) * (t - t_start)) / (t_end - t_start); 
        y = y_start + ((y_end - y_start) * (t - t_start)) / (t_end - t_start);
 
        trajectories[previous_person_id][1] = std::vector<double>{x, y}; 

        int state_nr_start = facilityLabels_allCategories_nr_day.at(category_id_start).at(facility_id_start); // in which state did the agent start his/her journey?
        int state_nr_end = facilityLabels_allCategories_nr_day.at(category_id_end).at(facility_id_end); 
        state_nr = in_which_state(state_nr_start, state_nr_end, t_start, t_end, t);
        trajectories_nr_state[previous_person_id][1] = state_nr; //number of state in Germany
      }
    }

    if (event_of_last_agent || last_event) {
      break;
    }

    if (previous_person_id != agent_id) { // new person -> add initial event data 
      added_extra_event = false;

      if (time == timestep_in_seconds) { // activity is happening exactly at timestep_in_seconds: add event
        x = facilityCoordinates_allCategories[category_id][facility_id][0]; 
        y = facilityCoordinates_allCategories[category_id][facility_id][1]; 
        state_nr = facilityLabels_allCategories_nr_day.at(category_id).at(facility_id);
        trajectories[agent_id][0] = std::vector<double>{x, y}; 
        trajectories_nr_state[agent_id][0] = state_nr; //number of state in Germany
      }
      else { // (time != timestep_in_seconds)
          if ((time > timestep_in_seconds) && (activity_type == 1)) { // activity end -> stays at same location
            x = facilityCoordinates_allCategories[category_id][facility_id][0]; 
            y = facilityCoordinates_allCategories[category_id][facility_id][1]; 
            state_nr = facilityLabels_allCategories_nr_day.at(category_id).at(facility_id);
            trajectories[agent_id][0] = std::vector<double>{x, y}; 
            trajectories_nr_state[agent_id][0] = state_nr; //number of state in Germany
          }
          else {
            int initial_activity_index = -1; 
            int next_index_activity;
            if (time > timestep_in_seconds) { // first activity is happening after timestep_in_seconds -> find activity at the end of the day
              int last_index_activity = -1;
              for (int j = i; j < dayData_size; j++) {
                if (dayData.at(j).at(2) != agent_id) {
                  last_index_activity = j-1;
                  break;
                }
              }
              if (last_index_activity == -1) { // last agent
                last_index_activity = dayData_size-1;
              }
              initial_activity_index = last_index_activity;
              next_index_activity = i;
            }
            else { // activity is happening too early
              // find last event before timestep_in_seconds
              for (int j = i; j < dayData_size; j++) { 
                if (dayData.at(j).at(2) != agent_id) { // next agent
                  break;
                }
                if (dayData.at(j).at(0) <= timestep_in_seconds) {
                  initial_activity_index = j;
                }
              }
              next_index_activity = initial_activity_index+1;
              if (next_index_activity >= dayData_size || dayData.at(next_index_activity).at(2) != agent_id) { // next event does not exist for this agent -> first activity of the day is the next event
                next_index_activity = i;
              }
            }
            
            if (dayData.at(initial_activity_index).at(0) == timestep_in_seconds) { 
              int facility_idx_initial = dayData.at(initial_activity_index).at(3); //facility index
              int category_idx_initial = dayData.at(initial_activity_index).at(4); //category index
              x = facilityCoordinates_allCategories[category_idx_initial][facility_idx_initial][0]; 
              y = facilityCoordinates_allCategories[category_idx_initial][facility_idx_initial][1]; 
              state_nr = facilityLabels_allCategories_nr_day.at(category_idx_initial).at(facility_idx_initial);
              trajectories[agent_id][0] = std::vector<double>{x, y}; 
              trajectories_nr_state[agent_id][0] = state_nr; //number of state in Germany
            }
            else if (dayData.at(initial_activity_index).at(1) == 0 && dayData.at(initial_activity_index).at(3) == dayData.at(next_index_activity).at(3) && dayData.at(initial_activity_index).at(4) == dayData.at(next_index_activity).at(4)) { // activity start and same location -> stays at same location
              int facility_idx_initial = dayData.at(initial_activity_index).at(3); //facility index
              int category_idx_initial = dayData.at(initial_activity_index).at(4); //category index
              x = facilityCoordinates_allCategories[category_idx_initial][facility_idx_initial][0]; 
              y = facilityCoordinates_allCategories[category_idx_initial][facility_idx_initial][1]; 
              state_nr = facilityLabels_allCategories_nr_day.at(category_idx_initial).at(facility_idx_initial);
              trajectories[agent_id][0] = std::vector<double>{x, y}; 
              trajectories_nr_state[agent_id][0] = state_nr; //number of state in Germany
            }
            else {
              if (next_index_activity == initial_activity_index) { // there is only one event -> initial_activity_index == i
                x = facilityCoordinates_allCategories[category_id][facility_id][0]; 
                y = facilityCoordinates_allCategories[category_id][facility_id][1]; 
                state_nr = facilityLabels_allCategories_nr_day.at(category_id).at(facility_id);
                trajectories[agent_id][0] = std::vector<double>{x, y};
                trajectories_nr_state[agent_id][0] = state_nr; //number of state in Germany  
              }
              else {
                // compute location of agent at timestep_in_seconds by interpolating between the two activities at index initial_activity_index and next_index_activity
                const auto& row_start = dayData.at(initial_activity_index);
                int facility_id_start = row_start.at(3);
                int category_id_start = row_start.at(4);
                const auto& facilities_start = facilityCoordinates_allCategories.at(category_id_start).at(facility_id_start);
                double x_start = facilities_start.at(0);
                double y_start = facilities_start.at(1);
                int t_start = row_start.at(0);
          
                const auto& row_end = dayData.at(next_index_activity);
                int facility_id_end = row_end.at(3);
                int category_id_end = row_end.at(4);
                const auto& facilities_end = facilityCoordinates_allCategories.at(category_id_end).at(facility_id_end);
                double x_end = facilities_end.at(0);
                double y_end = facilities_end.at(1);
                int t_end = row_end.at(0);

                int t = timestep_in_seconds; 
                if (t_end <= t_start) { // agent is changing location during the night
                  t_end += 24*60*60;
                }
                if (t < t_start) { // agent is changing location during the night
                  t += 24*60*60;
                }
                x = x_start + ((x_end - x_start) * (t - t_start)) / (t_end - t_start); 
                y = y_start + ((y_end - y_start) * (t - t_start)) / (t_end - t_start);

                trajectories[agent_id][0] = std::vector<double>{x, y};

                int state_nr_start = facilityLabels_allCategories_nr_day.at(category_id_start).at(facility_id_start); // in which state did the agent start his/her journey?
                int state_nr_end = facilityLabels_allCategories_nr_day.at(category_id_end).at(facility_id_end); 
                state_nr = in_which_state(state_nr_start, state_nr_end, t_start, t_end, t);
                trajectories_nr_state[agent_id][0] = state_nr; //number of state in Germany  
              }
            }      
          }
      }
      previous_person_id = agent_id;
    }

    if ((time == next_timestep_in_seconds) && (!added_extra_event)) { // no event added yet for this agent besides the artificial event at time timestep_in_seconds and next will be excatly at next_timestep_in_seconds, so not artificial!
      added_extra_event = true;

      x = facilityCoordinates_allCategories[category_id][facility_id][0]; 
      y = facilityCoordinates_allCategories[category_id][facility_id][1]; 
      state_nr = facilityLabels_allCategories_nr_day.at(category_id).at(facility_id);
      trajectories[agent_id][1] = std::vector<double>{x, y}; 
      trajectories_nr_state[agent_id][1] = state_nr; //number of state in Germany  
    }
    else if ((time > next_timestep_in_seconds) && (!added_extra_event)) { // no event added yet for this agent besides the (artificial) event at time timestep_in_seconds (and next will be after next_timestep_in_seconds)
      added_extra_event = true;
      if (activity_type == 1) { // activity end after next_timestep_in_seconds: agent stays at same location
        x = facilityCoordinates_allCategories[category_id][facility_id][0]; 
        y = facilityCoordinates_allCategories[category_id][facility_id][1]; 
        state_nr = facilityLabels_allCategories_nr_day.at(category_id).at(facility_id);

        trajectories[agent_id][1] = std::vector<double>{x, y}; 
        trajectories_nr_state[agent_id][1] = state_nr; //number of state in Germany  
      }
      else { 
        int facility_id_end = facility_id;
        int category_id_end = category_id;
        const auto& facilities_end = facilityCoordinates_allCategories.at(category_id_end).at(facility_id_end);
        double x_end = facilities_end.at(0);
        double y_end = facilities_end.at(1);  

        int idx_previous_event;
        if (dayData.at(i-1).at(2) == agent_id) { // previous event is from the same agent
          idx_previous_event = i-1;
        }
        else { //no previous event 
          // get last event of the day
          int last_index_activity = -1;
          for (int j = i; j < dayData_size; j++) {
            if (dayData.at(j).at(2) != agent_id) {
              last_index_activity = j-1;
              break;
            }
          }
          if (last_index_activity == -1) { // last agent
            last_index_activity = dayData_size-1; 
          }
          idx_previous_event = last_index_activity;
        }
        int previous_event_facility_id = dayData.at(idx_previous_event).at(3);
        int previous_event_category_id = dayData.at(idx_previous_event).at(4);

        double x_start, y_start;
        const auto& facilities_start = facilityCoordinates_allCategories.at(previous_event_category_id).at(previous_event_facility_id);
        x_start = facilities_start.at(0);
        y_start = facilities_start.at(1);
        int t_end = time;
        int t_start = dayData.at(idx_previous_event).at(0); 
        int t = next_timestep_in_seconds;
        if (t_end <= t_start) { // agent is changing location during the night
          t_end += 24*60*60;
        }
        if (t < t_start) { // agent is changing location during the night
          t += 24*60*60;
        }

        x = x_start + ((x_end - x_start) * (t - t_start)) / (t_end - t_start); 
        y = y_start + ((y_end - y_start) * (t - t_start)) / (t_end - t_start);

        trajectories[agent_id][1] = std::vector<double>{x, y}; 

        int state_nr_start = facilityLabels_allCategories_nr_day.at(previous_event_category_id).at(previous_event_facility_id); // in which state did the agent start his/her journey?
        int state_nr_end = facilityLabels_allCategories_nr_day.at(category_id_end).at(facility_id_end); 
        state_nr = in_which_state(state_nr_start, state_nr_end, t_start, t_end, t);
        trajectories_nr_state[agent_id][1] = state_nr; //number of state in Germany 
      }
    }
  }
  return std::make_tuple(trajectories, trajectories_nr_state); 
}

void create_jump_matrices(int dt_inv) {
  std::vector<std::string> days_str_traj = {"wt", "sa", "so"};
  int nbr_day_types = days_str_traj.size();
  std::vector<std::string> days_str_jump = {"wt_wt", "wt_sa", "sa_so", "so_wt"};
  int nbr_jump_matrices = days_str_jump.size();

  std::vector<int> previous_day = {0, 0, 1, 2};
  std::vector<int> current_day = {0, 1, 2, 0};

  std::vector<std::vector<std::vector<std::vector<std::vector<int>>>>> jump_matrix_agent_IDs(nbr_jump_matrices, std::vector<std::vector<std::vector<std::vector<int>>>>(dt_inv, std::vector<std::vector<std::vector<int>>>(nbr_federal_states, std::vector<std::vector<int>>(nbr_federal_states))));

  std::vector<gzFile> files(nbr_day_types, nullptr);
  for (int nr_day=0; nr_day<nbr_day_types; nr_day++) {
    std::string filename = "../../work/output/germany_trajectory_states_" + days_str_traj[nr_day] + addOn + "_dt_inv_" + std::to_string(dt_inv) + ".bin.gz";
    files[nr_day] = gzopen(filename.c_str(), "rb");
    if (!files[nr_day]) {
      std::cerr << "Cannot open trajectory file: " << filename << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }

  int agent_id = 0;
  std::vector<std::vector<int>> state_nr(nbr_day_types, std::vector<int>(dt_inv+1));
  while (true) {
    bool end_of_file = false;
    for (int nr_day=0; nr_day<nbr_day_types; nr_day++) {
      for (int step=0; step<=dt_inv; step++) {
        uint8_t state;
        int nbr_bytes = gzread(files[nr_day], &state, sizeof(state));
        if (nbr_bytes == 0 && nr_day == 0 && step == 0) {
          end_of_file = true;
          break;
        }
        if (nbr_bytes != sizeof(state)) {
          std::cerr << "Cannot read trajectory for agent " << agent_id << ", day " << nr_day << ", step " << step << std::endl;
          std::exit(EXIT_FAILURE);
        }
        state_nr[nr_day][step] = state;
      }
      if (end_of_file) {
        break;
      }
    }
    if (end_of_file) {
      break;
    }

    for (int idx=0; idx<nbr_jump_matrices; idx++) {
      for (int step=0; step<dt_inv; step++) {
        int prev_state_nr = state_nr[current_day[idx]][step];
        if (step == 0) {
          prev_state_nr = state_nr[previous_day[idx]][dt_inv];
        }
        int state = state_nr[current_day[idx]][step+1];
        if (prev_state_nr != state) {
          jump_matrix_agent_IDs[idx][step][prev_state_nr][state].push_back(agent_id);
        }
      }
    }
    agent_id++;
  }
  for (int nr_day=0; nr_day<nbr_day_types; nr_day++) {
    gzclose(files[nr_day]);
  }
  std::cout << "Total number of trajectories: " << agent_id << std::endl;

  for (int idx=0; idx<nbr_jump_matrices; idx++) {
    std::string filename_jump_agent_IDs = "../../work/input_data/global/germany_jump_matrix_agent_IDs_" + days_str_jump[idx] + addOn + "_dt_inv_" + std::to_string(dt_inv) + ".bin";
    std::ofstream file(filename_jump_agent_IDs, std::ios::binary);
    if (!file) {
      std::cerr << "Cannot open output file: " << filename_jump_agent_IDs << std::endl;
      std::exit(EXIT_FAILURE);
    }

    for (int step=0; step<dt_inv; step++) {
      for (int state_1=0; state_1<nbr_federal_states; state_1++) {
        for (int state_2=0; state_2<nbr_federal_states; state_2++) {
          const auto& agent_IDs = jump_matrix_agent_IDs[idx][step][state_1][state_2];
          int len = static_cast<int>(agent_IDs.size());
          file.write(reinterpret_cast<const char*>(&len), sizeof(int));
          if (len > 0) {
            file.write(reinterpret_cast<const char*>(agent_IDs.data()), len*sizeof(int));
          }
        }
      }
    }
    file.close();
    std::cout << "Saved jump matrices for " << days_str_jump[idx] << std::endl;
  }
}

int main(int argc, char *argv[]) {
  std::string config_file;
  for (int i = 1; i < argc; i++) {
    std::string arg = argv[i];

    if (arg == "--config" && i + 1 < argc) {
      config_file = argv[i+1];
      i++;
    }
  }

  if (config_file.empty()) {
    std::cerr << "Missing --config argument" << std::endl;
    return 1;
  }

  YAML::Node config = YAML::LoadFile(config_file);

  addOn = config["addOn"].as<std::string>(); 
  std::cout << "addOn: " << addOn << std::endl;

  for (int i = 0; i < stateLabels.size(); i++) {
    int model_index = config[stateLabels[i]].as<int>();
    if (model_index == -1) { // state not considered in any model
      continue;
    }
    if (model_index < 0 || model_index >= nbr_model_types) {
        std::cerr << "Invalid model type for " << stateLabels[i] << ": " << model_index << std::endl;
        return 1;
    }
    else {
      std::cout << "state " << stateLabels[i] << " is assigned to model type " << model_index << std::endl;
    }
  } 

  for (int model_type=0; model_type<nbr_model_types; model_type++) {
    for (int state_idx=0; state_idx<stateIndices_all_models[model_type].size(); state_idx++) {
      int bundesland = stateIndices_all_models[model_type][state_idx];
      std::cout << "bundesland " << bundesland << ", model_type " << model_type << ", state_idx " << state_idx << std::endl;
      model_type_of_domain[bundesland] = model_type;
      local_index[bundesland] = state_idx;
    }
  }

  //////////
  bool with_restriction = true; 
  double population_scale = 4.0;
  int dt_inv = 48; // 30 min

  std::vector<std::string> days_str_traj = {"wt", "sa", "so"};

  for (int nr_day=0; nr_day<nbr_day_types; nr_day++) {
    initial_nr_day = nr_day;
    std::cout << "nr_day " << nr_day << std::endl;

    ABModel abm(population_scale, with_restriction, dt_inv); 
    abm.readEventData(nr_day); 
    abm.readFacilityCoordinates_allCategories();
    abm.readFacilityCoordinates_home();

    int nbr_trajectories = abm.nbr_trajectories;
    std::cout << "total number of Trajectories: " << nbr_trajectories << std::endl;

    const auto& eventData = abm.eventData; //num Events, cols: time in seconds, activity type, person id, facility index (corresponding to all facilities), category index (corresponding to facility_categories)
    const auto& facilityCoordinates_allCategories = abm.facilityCoordinates_allCategories;
    const auto& facilityCoordinates_home = abm.facilityCoordinates_home;
    const auto& facilityLabels_allCategories = abm.facilityLabels_allCategories;

    std::vector<std::vector<std::tuple<double, double, int>>> trajectories(nbr_trajectories, std::vector<std::tuple<double, double, int>>(dt_inv+1, std::make_tuple(0.0, 0.0, 0)));

    std::vector<std::vector<std::vector<double>>> trajectory_partial;
    std::vector<std::vector<int>> trajectory_partial_nr_state;
    std::tie(trajectory_partial, trajectory_partial_nr_state) = create_trajectories(nbr_trajectories, eventData, facilityCoordinates_allCategories, facilityCoordinates_home, facilityLabels_allCategories,
      dt_inv, 0, nr_day);

    for (int agent_idx=0; agent_idx<nbr_trajectories; agent_idx++) {
      std::get<0>(trajectories[agent_idx][0]) = trajectory_partial[agent_idx][0][0]; // x
      std::get<1>(trajectories[agent_idx][0]) = trajectory_partial[agent_idx][0][1]; // y
      std::get<2>(trajectories[agent_idx][0]) = trajectory_partial_nr_state[agent_idx][0]; // state

      std::get<0>(trajectories[agent_idx][1]) = trajectory_partial[agent_idx][1][0]; // x
      std::get<1>(trajectories[agent_idx][1]) = trajectory_partial[agent_idx][1][1]; // y
      std::get<2>(trajectories[agent_idx][1]) = trajectory_partial_nr_state[agent_idx][1]; // state
    }

    for (int steps=1; steps<dt_inv; steps++) {
      std::cout << "step " << steps << std::endl;
      std::tie(trajectory_partial, trajectory_partial_nr_state) = create_trajectories(nbr_trajectories, eventData, facilityCoordinates_allCategories, facilityCoordinates_home, facilityLabels_allCategories,
        dt_inv, steps, nr_day);

      for (int agent_idx=0; agent_idx<nbr_trajectories; agent_idx++) {
        std::get<0>(trajectories[agent_idx][steps+1]) = trajectory_partial[agent_idx][1][0]; //x
        std::get<1>(trajectories[agent_idx][steps+1]) = trajectory_partial[agent_idx][1][1]; //y
        std::get<2>(trajectories[agent_idx][steps+1]) = trajectory_partial_nr_state[agent_idx][1]; //state number
      }
    }

    std::string filenameStates = "../../work/output/germany_trajectory_states_" + days_str_traj[nr_day] + addOn + "_dt_inv_" + std::to_string(dt_inv) + ".bin.gz";
    gzFile outfileStates = gzopen(filenameStates.c_str(), "wb");
    if (!outfileStates) {
      std::cerr << "Cannot open trajectory file: " << filenameStates << std::endl;
      std::exit(EXIT_FAILURE);
    }
    for (const auto& agent : trajectories) {
      for (const auto& entry : agent) {
        uint8_t state = static_cast<uint8_t>(std::get<2>(entry));
        if (gzwrite(outfileStates, &state, sizeof(state)) != sizeof(state)) {
          std::cerr << "Error writing trajectory file: " << filenameStates << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
    }
    if (gzclose(outfileStates) != Z_OK) {
      std::cerr << "Error writing trajectory file: " << filenameStates << std::endl;
      std::exit(EXIT_FAILURE);
    }

    std::string filename = "../../work/output/germany_trajectories_" + days_str_traj[nr_day] + "_dt_inv_" + std::to_string(dt_inv) + ".bin.gz";
    if (!std::filesystem::exists(filename)) {
      gzFile outfile = gzopen(filename.c_str(), "wb");
      if (!outfile) {
        std::cerr << "Cannot open trajectory file: " << filename << std::endl;
        std::exit(EXIT_FAILURE);
      }
      for (const auto& agent : trajectories) {
        for (const auto& entry : agent) {
          float x = static_cast<float>(std::get<0>(entry));
          float y = static_cast<float>(std::get<1>(entry));
          if (gzwrite(outfile, &x, sizeof(x)) != sizeof(x) || gzwrite(outfile, &y, sizeof(y)) != sizeof(y)) {
            std::cerr << "Error writing trajectory file: " << filename << std::endl;
            std::exit(EXIT_FAILURE);
          }
        }
      }
      if (gzclose(outfile) != Z_OK) {
        std::cerr << "Error writing trajectory file: " << filename << std::endl;
        std::exit(EXIT_FAILURE);
      }
      std::cout << "Saved trajectories for " << days_str_traj[nr_day] << std::endl;
    }
    else {
      std::cout << "Coordinate trajectories already exist: " << filename << std::endl;
    }
  }

  create_jump_matrices(dt_inv);
  std::cout << "done" << std::endl;
}
#endif