library(truncnorm)
setwd("C:\\Users\\ptsir\\OneDrive\\Desktop\\projects\\INSIGHT\\IVIVE")

nominal_doses <- c(0.02,0.1,0.2, 1,2,10,20,50,100) #uM
N_con <- length(nominal_doses)
N_iter <- 1
C_free = matrix(rep(NA, N_iter*N_con), nrow = N_iter)

for (i in 1:N_iter){
    C_nom <- nominal_doses #mol/L
    #for PFOS, 50 and 100 uM were cytotoxic at all days
    cells_per_well <- 3000#round(runif(1,1500, 4000)) usually cell seeding 1500-5000 doi:10.1002/cpt.2887
    # https://bionumbers.hms.harvard.edu/bionumber.aspx?id=113237&ver=2#:~:text=Comments%20P,the%20same%20amount%20of%20DNA
    # 10.1016/j.jprot.2016.01.016--> primary hepatocytes have around around 600 pg of protein per cell,
    # 10.1016/j.jprot.2016.01.016-->  PHH volume: 3000um^3, HepG2: 850 um^3
    # assuming protein density 1.35 g/mL, water density 1 g/mL, lipid = 0.9g/mL
    # Assuming the same percentages of water, lipid and protein content and differences only due to size 
    cv = 1 # coefficient of variation
    mean_protein <- 2.87E-04 * 3000/850 #mL per million cells 
    mean_water <- 2.65E-03 * 3000/850 #mL per million cells 
    mean_lipid <- 9.69E-05 * 3000/850 #mL per million cells 
    
    cell_water_content <-  mean_protein#rtruncnorm(1, a=0, b=10, mean=mean_water, sd=mean_water*cv) #mL per million cells, 
    cell_protein_content <- mean_water#rtruncnorm(1, a=0, b=10, mean=mean_protein, sd=mean_protein*cv) #mL per million cells
    cell_lipid_content <- mean_lipid#rtruncnorm(1, a=0, b=10, mean=mean_lipid, sd=mean_lipid*cv)  #mL per million cells
    
    medium_protein_content <- 0#1.59 #mL/L
    medium_lipid_content <- 0#0.15 #mL/L
    serum_protein_content <- 0#52.76 #mL/L
    serum_lipid_content <- 0#1.57 #mL/L
    serum_fraction <- 0#0.1
    
    # Medium volumes
    V_medium <- 100#round(runif(1,100, 200))#6 #uL
    V_prot_medium <- ((1-serum_fraction)*medium_protein_content + serum_fraction*serum_protein_content)*V_medium/1000
    V_lip_medium <-  ((1-serum_fraction)*medium_lipid_content + serum_fraction*serum_lipid_content)*V_medium/1000; 
    V_water_medium <- V_medium - V_prot_medium - V_lip_medium
    VF_prot_medium <- V_prot_medium/V_medium 
    VF_lip_medium <- V_lip_medium/V_medium 
    VF_water_medium <- V_water_medium/V_medium 
    
    
    # Cell volumes
    V_water_cell <- 1000*cell_water_content*cells_per_well/1e6 
    V_prot_cell <- 1000*cell_protein_content*cells_per_well/1e6  
    V_lip_cell <- 1000*cell_lipid_content*cells_per_well /1e6
    V_cell <- V_water_cell + V_prot_cell + V_lip_cell
    VF_prot_cell <-  V_prot_cell/V_cell  
    VF_lip_cell <- V_lip_cell/V_cell 
    VF_water_cell <- V_water_cell/V_cell
    
    
    V_sys <- V_medium+V_cell
    V_water_sys <- V_water_medium + V_water_cell
    V_prot_sys <- V_prot_medium + V_prot_cell 
    V_lip_sys <- V_lip_medium + V_lip_cell
    VF_prot_sys <- V_prot_sys/V_sys 
    VF_lip_sys <- V_lip_sys/V_sys 
    VF_water_sys <- V_water_sys/V_sys 
    
    K_bsa_w_neutral <- 0; K_bsa_w_ion <- 0; K_lip_w_neutral <- 0; K_lip_w_ion <- 0;
    
    
    pKa <- 3
    pH <- 7.4
    frac_neutral <- 1/(1+10^(pH-pKa)) 
    frac_ion <- 1-frac_neutral
    D_bsa_w <- 10^(-0.381*log(nominal_doses, base = 10) +4.91)#frac_neutral*K_bsa_w_neutral + frac_ion*K_bsa_w_ion; 
    D_lip_w <- 10^4.89#frac_neutral*K_lip_w_neutral + frac_ion*K_lip_w_ion
    
    D_medium_w <- VF_prot_medium*D_bsa_w+VF_lip_medium*D_lip_w+VF_water_medium
    D_cell_w <- VF_prot_cell*D_bsa_w+VF_lip_cell*D_lip_w+VF_water_cell
    D_medium_cell <- D_medium_w/D_cell_w
    
    f_cell <- (1 + D_medium_cell*V_medium/V_cell)^(-1)
    f_medium <- 1-f_cell
    
    f_free_medium <- (1+D_bsa_w*V_prot_medium/V_water_medium + D_lip_w*V_lip_medium/V_water_medium +
                        D_cell_w*V_cell/V_water_medium)^(-1)
    
    f_mem <- (1 +(1/D_lip_w)*V_water_cell/V_lip_cell + (D_bsa_w/D_lip_w)* V_prot_cell/V_lip_cell+
                (D_medium_w/D_lip_w)*V_water_medium/V_lip_cell)^(-1)
    
    C_free[i,] <- C_nom * f_free_medium * V_sys/V_water_medium
  
}

df = data.frame(observed = nominal_doses, predictions = apply(abs(C_free),2,mean), 
                sd =  apply(abs(C_free),2,sd))

df = data.frame(nominal = nominal_doses, free = apply(abs(C_free),2,mean))

write.csv(df, "PFOS_free_concentration.csv")
library(ggplot2)

# Create the plot
ggplot(df, aes(x = observed, y = predictions)) +
  geom_point(size = 4, color = "blue") +  # Scatter plot with a fixed color
  geom_errorbar(aes(ymin = predictions - sd, ymax = predictions + sd), width = 0.1, color = "blue") +  # Error bars
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +  # y = x line
  labs(x = "Nominal Concentration (uM)", y = "Free Concentrations") +
  xlim(0,120)+
  ylim(0,120)+
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text = element_text(size = 18, color = "black"),
    axis.title = element_text(size = 16, face = "bold"),
    legend.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    legend.text = element_text(size = 16),
    panel.grid.major = element_line(color = "gray80", linetype = "dotted"),
    panel.grid.minor = element_blank()
  )


