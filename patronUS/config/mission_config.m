function mission = mission_config()
% Mission-level parameters of the multiphase optimisation
% (main_mission_optimizer): VTOL take-off -> hover hold -> transition ->
% max-range cruise. The aircraft, models, actuators and the per-segment
% bounds, path constraints and objectives come from each segment's own
% config (vtol_config, transition_config, cruise_segment_config); only
% what ties the segments into one mission is set here.
%
%   S1  VTOL take-off to h_climb, min SOC drop + control-rate regulariser
%   S2  hover hold at the end of S1 for t_hover, not optimised
%   S3  transition to cruise, min jerk; ends at the max-range speed of S4
%   S4  max-range cruise until SOC_f (end of the mission)

mission.h_climb = 30;                    % [m] Climb height of S1 (= altitude of S2, S3, S4)
mission.t_hover = 5;                     % [s] Duration of the hover hold S2
mission.M_hover = 20;                    % RK4 steps of S2 inside the NLP (hover_hold_3GDL)
mission.M_hover_post = 50;               % RK4 steps of S2 for post-processing
mission.SOC_f   = 0.3;                   % [-] End of the mission (end of S4)

% Joint (polish) NLP: J = sum_k w_k*J_k + control-rate regularisers of
% every phase. Each J_k is the segment's own non-dimensional objective
% (S1: SOC drop in %, S3: jerk + time term, S4: -range/x_ref), O(1) each.
mission.w = struct('S1', 1, 'S3', 1, 'S4', 1);

% Transcription: stages of each segment of the chain, and of the joint NLP
% (warm-started from the chain)
mission.chain_transcription  = ["trapezoidal", "hermite_simpson"];
mission.polish_transcription = "hermite_simpson";
% Standalone S4, only used for the max-range speed V*: trapezoidal is
% enough (V* and range agree with Hermite-Simpson to ~1e-5)
mission.vstar_transcription  = "trapezoidal";
mission.polish               = true;     % false: stop after the chain

% Post-processing
mission.slack_vars    = 6;               % Bound-slack panel of the IPOPT diagnosis: variables closest to their bounds (S1, S3)
mission.activity_rows = 6;               % Panels per constraint-activity page
mission.animate = false;                 % Animation of S1-S3 (Images/mission_S1_S3_animation.mp4, ~750 frames, several minutes)

end
