Beatle_model.m /// Includes all the ODEs to solve


function [dPdt, dTdt] = beatle (t,y)
%y = [P,T,xwG,xBQ, xHQ, xhp , xwL]
%%%Filling in constant values
del_H1 = -98200 ; %J/mol, heat of Reaction 1
del_H2 = -108300 ; %J/mol, heat of Reaction 2, the combined one
h = 10 ; %W/m^2-K, film heat transfer coefficient
Ac = pi*0.0006*0.0001 ; %m^2, chamber internal surface area
C_hp = 89 ; %J/mol-K, specific heat capacity of hydrogen peroxide
C_HQ = 75.3 ; %J/mol-K, specific heat capacity of hydroquinone
C_BQ = 75.3 ; %J/mol-K; specific heat capacity of benzoquinone
C_wL = 75.3 ; %J/mol-K; specific heat capacity of liquid water
C_O2 = 30.0 ; %J/mol-K; specific heat capacity of oxygen
C_c = 100 ;  %J/mol-K; specific heat capacity of chamber wall
T_ref = 290 ; %K; reference temperature (ambient temperature)
% h_wV = 40680 ; %J/mol; specific enthalpy of water vapour
m_c = 10e-6 ; %mol; molar mass of chamber wall
Vbar_hp = 2.32*10e-5; %m^3/mol; molar volume of hydrogen peroxide
Vbar_HQ = 8.46*10e-5; %m^3/mol; molar volume of hydroquinone
Vbar_BQ = 8.24*10e-5; %m^3/mol; molar volume of benzoquinone
Vbar_wL = 1.8*10e-5; %m^3/mol; molar volume of liquid water
R = 8.314 ; %J/mol-K, gas constant
A1 = 5*10e7; %1/s, Arrhenius factor for reaction 1
A2 = 5*10e7; %1/s, Arrhenius factor for reaction 2
Ea1 = 3.8*10e4; %J/mol, Activation energy for reaction 1
Ea2 = 3.8*10e4; %J/mol, Activation energy for reaction 2
P_res = 109000; %Pa, pressure in the reservoir from time zero
r_in = 0.0003; %m, radius of inlet tube, can change, not defined in the paper
L = 0.0001; %m, length of the inlet rube
Mu_in = 0.001; %Pa-s, viscosity of inlet liquid
P0 = 101000; %Pa, ambient pressure
P_inclose = 105000; %Pa, inlet valve closing pressure, can change
phi_hp = 0.2; %volume fraction of hydrogen peroxide in inlet
phi_HQ = 0.02; %volume fraction of hydroquinone in the inlet
Cd = 0.97; %discharge coefficient of the outlet
r_out = 0.0003; %m, radius of chamber outlet
M_BQ = 0.108; %kg/mol, molecular mass of benzoquinone
M_hp = 0.034; %kg/mol, molecular mass of hydrogen peroxide
M_HQ = 0.110; %kg/mol, molecular mass of hydroquinone
M_O2 = 0.016; %kg/mol, molecular mass of oxygen
M_w = 0.018; %kg/mol, molecular mass of water
V=pi*0.003*0.0003*0.0003; %chamber volume, pi r square l
%initalising P and molefractions
%P = P_inclose;
xwL_0 = 0.81;
xhp_0 = 0.17;
xHQ_0 = 0.02;
xBQ_0 = 0;
xO2_0 = 0;
xwG_0 = 0;
%inlet flow constriction factor
epsilon = (P_inclose-y(1))/(P_inclose -P0);
%volumetric flow rate inside the chamber
F_in = (P_res-y(1))*r_in^4*pi*epsilon/(8*L*Mu_in);
%specific molar volume of reactants
Vbar_in = Vbar_wL*xwL_0 + Vbar_hp*xhp_0 +Vbar_HQ*xHQ_0;
%total moles in
N_total_in = 0 ;
N_total_in = N_total_in + ((F_in*t)/(Vbar_in)) ;
%relate the molefractions
y(3) + y(5) + y(6) + y(7) + xO2 + y(4) == 1;
%%%%%%% CHAMBER %%%%%%%%%%
% initalise
N_total = N_total_in
N_wL= y(7)*N_total;
N_hp= y(6)*N_total;
N_HQ = y(5) *N_total;
N_BQ = y(4) * N_total;
N_O2 = xO2 * N_total;
N_wV = y(3) *N_total;
%rate of reaction in terms of concentration, activation energy and
%arrhenius constants
R1= N_hp*A1*exp(-Ea1/(R*y(2)));
R2 = N_HQ*A2*exp(-Ea2/(R*y(2)));
%
dN_hpdt= diff (N_hp , t)
dN_wdt= diff (N_w , t)
dN_O2dt = diff(N_O2,t)
dN_HQdt = diff(N_HQ ,t)
dN_BQdt = diff(N_BQ , t)
%total moles in chamber
N_total = Nw_w+N_hp+N_HQ+N_BQ+N_O2 ;
%mole fraction of each reactant and product
%density of mixture
rho_mix = M_w*y(7)+M_hp*y(6)+M_HQ*y(5) + M_BQ*y(4) + M_O2*xO2 + M_w*y(3);
%volume of each component obtained using their specific volume
V_hp = N_hp*Vbar_hp;
V_HQ = N_HQ*Vbar_HQ;
V_BQ = N_BQ*Vbar_BQ;
V_wL = N_wL*Vbar_wL;
V_l = V_wL+V_BQ+V_HQ+V_hp;
V_g = V-V_l;
%specific molar volume of mixture in chamber
Vbar_mix = Vbar_wL*y(7)+Vbar_hp*y(6)+Vbar_HQ*y(5)+Vbar_BQ*y(4)+V_g;
%volumetric flow rate out of the chamber
F_out=Cd*sqrt(2*(y(1)-P0)/rho_mix)*r_out^2*pi;
%molar flow rate out of the chamber of various components
WwL_out = y(7)*F_out/Vbar_mix;
Whp_out = y(6)*F_out/Vbar_mix;
WHQ_out = y(5)*F_out/Vbar_mix;
WBQ_out = y(4)*F_out/Vbar_mix;
WwV_out = y(3)*F_out/Vbar_mix;
WO2_out = xO2*F_out/Vbar_mix;
%molar flow rate into the chamber
WHQ_in = phi_HQ*F_in/Vbar_in;
Whp_in = phi_hp*F_in/Vbar_in;
Ww_in = (1-phi_hp - phi_HQ) *F_in/Vbar_in;
%mass balance on each component
dN_hpdt=Whp_in-Whp_out-R1;
dN_wdt=Ww_in-WwL_out-WwV_out+R1+R2;
Nw_w=N_wL+ N_wV; %total moles of water
dN_O2dt = -Whp_out+(R1-R2)/2;
dN_HQdt = WHQ_in - WHQ_out - R2;
dN_BQdt = -WBQ_out + R2;
%specific enthalpy of water
h_wV = M_w*(-1.56*(T_sat-273.15)^2 + 1916.34*(T_sat-273.15) + 2416597 + 1904*(y(2)-T_sat)) ;
%heat going out
Q_out = (WwL_out*C_wL + Whp_out*C_hp + WHQ_out*C_HQ + WBQ_out*C_BQ)*(y(2)-T_ref) + WwV_out*h_wV+WO2_out*h_O2;
%enthalpy vlaues of reaction mixture and chamber wall
HR = (N_hp*C_hp + N_HQ*C_HQ + N_BQ*C_BQ + N_wL*C_wL + N_O2*C_O2)*(y(2)-T_ref) + N_wV*h_wV; %H2 ki enthalpy include nahi ki kyuki it cancels out in the reaction
Hc = m_c*C_c*(Tc-T_ref); %enthalpy of wall ki value nahi pata
%heat balance on reaction mixture and chamber
dHRdt = -Q_out - del_H1*R1- - del_H2*R2 - h*Ac*(y(2)-Tc);
dHcdt = h*Ac*(y(2)-Tc);
%relate differential variables
dHRdt = diff (HR,t);
dHcdt = diff(Hc,t);
%partial pressure of water vapour (based on if liquid water exists in the
%reaction mixture or not)
if V_wL > 0
   P_wV = exp (23.423 - 3955.6/(y(2)-40.65));
else
   P_wV = N_wV*R*y(2)/V_g;
end
%partial pressure of oxygen
P_O2 = N_O2*R*y(2)/V_g;
%total pressure inside chamber
y(1)=P_wV+P_O2;
%specific molar volume of gas
Vbar_g = R*y(2)/y(1);
%output of function, pressure vs time graph
dPdt = (dN_hpdt+dN_wdt+dN_O2dt+dN_HQdt+dN_BQdt)*R*y(2)/V;
C_total = (N_hp * C_hp + N_HQ * C_HQ + N_BQ * C_BQ + N_wL * C_wL + N_O2 * C_O2);
dTdt = (dHRdt + dHcdt) / C_total;
%N_wL = (1-phi_HQ-phi_hp)*Vbar_mix *(N_total/Vbar_wL)
%%%%%%% ODE SOLVER %%%%%%%
end


Beatle_solver.m /// USES ODE15 TO SOLVE THE EQNS

clear
clc
tspan = [0 15000];
%initial values in moles
xwL_0 = 0.81;
xhp_0 = 0.17;
xHQ_0 = 0.02;
xBQ_0 = 0;
xO2_0 = 0;
xwG_0 = 0;
P_res = 109000
T_ref = 290; %kelvin
y0 = [P_res , T_ref , xwG_0 , xBQ_0 , xHQ_0, xhp_0 , xwL_0]
[t, y] = ode15s(@beatle, tspan, y0);
plot (y(1),t)
xlabel('time');
ylabel('Pressure');
plot (y(2),t)
xlabel('time');
ylabel('Temperature');