function options=mechanism_options
options=struct('event_tolerance',2e-11,'root_tolerance',2e-12,'coefficient_tolerance',2e-13,'polynomial_value_tolerance',2e-11,'displacement_tolerance',1e-11,'identity_relative_tolerance',5e-11,'verification_relative_tolerance',1e-8,'maximum_rf_cells',10000,'amplitude_limits',[.01,1.2],'exponents',[3,5],'demand_scale',108.22536130248884);
end
