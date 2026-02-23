%% Model 1, 2, 3
addpath(genpath('General_brain_outcomes/Vertex/'))
addpath(genpath('General_brain_outcomes/Vertex/fdr2'))

lh_AP_M1='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/lh.AP.M1.15.glm/M1_C/sig.mgh';
rh_AP_M1='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/rh.AP.M1.15.glm/M1_C/sig.mgh';
fdr2(lh_AP_M1, rh_AP_M1)

lh_AP_M2='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/lh.AP.M2.15.glm/M2_C/sig.mgh';
rh_AP_M2='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/rh.AP.M2.15.glm/M2_C/sig.mgh';
fdr2(lh_AP_M2, rh_AP_M2)

lh_AP_M3='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/lh.AP.M3.15.glm/M3_C/sig.mgh';
rh_AP_M3='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/rh.AP.M3.15.glm/M3_C/sig.mgh';
fdr2(lh_AP_M3, rh_AP_M3)

lh_AP_M4='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/lh.AP.M4.15.glm/M4_C/sig.mgh';
rh_AP_M4='General_brain_outcomes/Vertex/glm/PE_18_1_22_0/rh.AP.M4.15.glm/M4_C/sig.mgh';
fdr2(lh_AP_M4, rh_AP_M4)


