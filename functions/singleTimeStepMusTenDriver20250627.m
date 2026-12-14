function [hsE] = singleTimeStepMusTenDriver20250627(...
    time_step, current_delta_cdl, pCa_value, tendon_stiffness, ...
    current_length, isTendon, hsE_obj,current_cmd_length)

% REUSE THE PERSISTENT OBJECT instead of creating new one
hsE = hsE_obj;

% Update only the properties that change each time step
hsE.pCa_perStep = pCa_value;

if isTendon == 1
    hsE.tendon_stiffness = tendon_stiffness;
    hsE.cmd_length = current_cmd_length;  % Use current length, not initial
    hsE.hs_length = current_length;   % Use current length, not initial
    
    x_new = mtu_balance_forces_for_spindle20250627(hsE);
    x_adj = x_new - hsE.hs_length;
    hsE.forwardStep(0, x_adj, 0, 0, 1);
    
    hsE.forwardStep(time_step, 0, 0, 1, 0);
    
    x_new = mtu_balance_forces_for_spindle20250627(hsE);
    x_adj = x_new - hsE.hs_length;
    hsE.forwardStep(0, x_adj, current_delta_cdl, 0, 1);
else
    hsE.cmd_length = current_cmd_length;  % Use current length, not initial
    hsE.hs_length = current_length;   % Use current length, not initial
    delta_hsl = current_delta_cdl;
    hsE.forwardStep(time_step, delta_hsl, current_delta_cdl, 1, 1);
end

end