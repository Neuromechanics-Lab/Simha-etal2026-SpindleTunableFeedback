function [hsB, hsC] = singleTimeStepSarcSimDriverIntrafusal20250627(...
    time_step, delta_cdl, pCa_B, pCa_C, current_length_B, current_length_C, ...
    current_cmd_length_B, current_cmd_length_C, hsB_obj, hsC_obj)

% REUSE THE PERSISTENT OBJECTS instead of creating new ones
hsB = hsB_obj;
hsC = hsC_obj;

% Update only the properties that change each time step
hsB.pCa_perStep = pCa_B;
hsC.pCa_perStep = pCa_C;

% Cache the delta_cdl value to avoid repeated indexing
current_delta_cdl = delta_cdl;

% SET CURRENT LENGTH - separate values for bag and chain
hsB.hs_length = current_length_B;
hsC.hs_length = current_length_C;

% Use previous cmd_length - separate values for bag and chain
hsB.cmd_length = current_cmd_length_B;
hsC.cmd_length = current_cmd_length_C;  

% Slack checking logic - use object properties directly
checkSlack_B = (hsB.hs_force <= 1e3);
checkSlack_C = (hsC.hs_force <= 1e3);

% BAG FIBER PROCESSING
if checkSlack_B
    xB = find_hsl_from_force_spindle20250627(hsB, 0.0);
    if hsB.cmd_length < xB
        hsB.hs_force = 0;
        slack_modeB = 1;
        adj_lengthB = xB - hsB.hs_length;
        hsB.forwardStep(0.0, adj_lengthB, 0, 0, 1);
    else
        slack_modeB = 0;
    end
    
    if slack_modeB
        % Cross bridge evolution takes up slack
        hsB.forwardStep(time_step, 0.0, 0.0, 1, 0);
        xB = find_hsl_from_force_spindle20250627(hsB, 0);
        new_lengthB = max(xB, hsB.cmd_length);
        adj_lengthB = new_lengthB - hsB.hs_length;
        hsB.forwardStep(time_step, adj_lengthB, current_delta_cdl, 0, 1);
    else % length control
        delta_hslB = current_delta_cdl;
        hsB.forwardStep(time_step, delta_hslB, current_delta_cdl, 1, 1);
    end
else % Assume length control
    delta_hslB = current_delta_cdl;
    hsB.forwardStep(time_step, delta_hslB, current_delta_cdl, 1, 1);
end

% CHAIN FIBER PROCESSING
if checkSlack_C
    xC = find_hsl_from_force_spindle20250627(hsC, 0.0);
    if hsC.cmd_length < xC
        hsC.hs_force = 0;
        slack_modeC = 1;
        adj_lengthC = xC - hsC.hs_length;
        hsC.forwardStep(0.0, adj_lengthC, 0, 0, 1);
    else
        slack_modeC = 0;
    end
    
    if slack_modeC
        % Cross bridge evolution takes up slack
        hsC.forwardStep(time_step, 0.0, 0.0, 1, 0);
        xC = find_hsl_from_force_spindle20250627(hsC, 0);
        new_lengthC = max(xC, hsC.cmd_length);
        adj_lengthC = new_lengthC - hsC.hs_length;
        hsC.forwardStep(time_step, adj_lengthC, current_delta_cdl, 0, 1);
    else % length control
        delta_hslC = current_delta_cdl;
        hsC.forwardStep(time_step, delta_hslC, current_delta_cdl, 1, 1);
    end
else % Assume length control
    delta_hslC = current_delta_cdl;
    hsC.forwardStep(time_step, delta_hslC, current_delta_cdl, 1, 1);
end

end