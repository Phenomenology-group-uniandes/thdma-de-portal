import numpy as np
import pandas as pd
import casasibarra_charged 
import kappa_calculator
import scipy as scp
from smmcmc import smmcmc
from scipy.interpolate import interp1d

def lambda_1fixed(parameters):
    other=parameters["OTHER"]
    lambda_1=(other["mH"]**2)/(other["v"]**2)
    return lambda_1

def G1_function(x):
    if (1-x<0):
        raise ValueError("log argument must be non-negative")
        return None
    else:
        G1=(x+(1-x)*np.log(1-x))/(x)
        return G1

def uni_per_natu_potentialparams(blocks):
    minparblock = blocks["MINPAR"]
    lambda2= minparblock["lambda2Input"]
    lambda3= minparblock["lambda3Input"]
    lambda4= minparblock["lambda4Input"]
    lambda5= minparblock["lambda5Input"]
    lambdaphi= minparblock["lambdaphiInput"]
    lambdaetaphi= minparblock["lambdaetaphiInput"]
    lambdahphi= minparblock["lambdahphiInput"]

    return( np.abs(lambda2)<=4*np.pi and
            np.abs(lambda3)<=4*np.pi and
            np.abs(lambda4)<=4*np.pi and
            np.abs(lambda5)<=4*np.pi and
            np.abs(lambdaphi)<=4*np.pi and
            np.abs(lambdaetaphi)<=4*np.pi and
            np.abs(lambdahphi)<=4*np.pi
            )
        
def uni_per_natu_yukawas(blocks):
    try:
        real_yukawas=blocks["YNIN"]
        imag_yukawas=blocks["IMYNIN"]

        y11= real_yukawas["yN(1,1)"]+1j*imag_yukawas["IyN(1,1)"]
        y12= real_yukawas["yN(1,2)"]+1j*imag_yukawas["IyN(1,2)"]
        y13= real_yukawas["yN(1,3)"]+1j*imag_yukawas["IyN(1,3)"]
        y21= real_yukawas["yN(2,1)"]+1j*imag_yukawas["IyN(2,1)"]
        y22= real_yukawas["yN(2,2)"]+ 1j*imag_yukawas["IyN(2,2)"]
        y23= real_yukawas["yN(2,3)"]+1j*imag_yukawas["IyN(2,3)"]
        y31= real_yukawas["yN(3,1)"]+1j*imag_yukawas["IyN(3,1)"]
        y32= real_yukawas["yN(3,2)"]+1j*imag_yukawas["IyN(3,2)"]
        y33= real_yukawas["yN(3,3)"] +1j*imag_yukawas["IyN(3,3)"]
    except Exception:
        return False

    yukawas = [y11, y12, y13, y21, y22, y23, y31, y32, y33]
    if not all(np.isfinite(np.real(y)) and np.isfinite(np.imag(y)) for y in yukawas):
        return False

    return all((np.abs(y)**2 <= 4*np.pi) for y in yukawas)

def real_unitarity(blocks):
    minparblock = blocks["MINPAR"]
    lambda1= minparblock["lambda1Input"]
    lambda2= minparblock["lambda2Input"]
    lambda3= minparblock["lambda3Input"]
    lambda4= minparblock["lambda4Input"]
    lambda5= minparblock["lambda5Input"]
    lambdaphi= minparblock["lambdaphiInput"]
    lambdaetaphi= minparblock["lambdaetaphiInput"]
    lambdahphi= minparblock["lambdahphiInput"]

    b1=abs(lambda3+2*lambda4+3*lambda5)
    b2=abs(lambda3+2*lambda4-3*lambda5)
    b3=abs(2*lambdaphi)
    b4=abs(lambdaetaphi)
    b5=abs(lambdahphi)
    b6=0.5*abs(lambda1+lambda2+np.sqrt((lambda1-lambda2)**2+4*lambda5**2))
    b7=0.5*abs(lambda1+lambda2-np.sqrt((lambda1-lambda2)**2+4*lambda5**2))
    b8=abs(lambda3+lambda4)
    b9=abs(lambda3-lambda4)
    b10=abs(lambda3+lambda5)
    b11=abs(lambda3-lambda5)
    b12=0.5*abs(lambda1+lambda2+np.sqrt((lambda1-lambda2)**2+4*lambda4**2))
    b13=0.5*abs(lambda1+lambda2-np.sqrt((lambda1-lambda2)**2+4*lambda4**2))

    a= -4*lambdaphi - 3*lambda1 - 3*lambda2
    b=(-2*lambdahphi**2
         -2*lambdaetaphi**2
         +12*lambdaphi*lambda1
         -4*lambda3**2
         -4*lambda3*lambda4
         -lambda4**2
         +12*lambdaphi*lambda2
         +9*lambda1*lambda2)
    c = (6*lambda1*lambdaetaphi**2
         +6*lambda2*lambdahphi**2
         -8*lambda3*lambdahphi*lambdaetaphi
         -4*lambda4*lambdahphi*lambdaetaphi
         +16*lambdaphi*lambda3**2
         +16*lambdaphi*lambda3*lambda4
         +4*lambdaphi*lambda4**2
         -36*lambdaphi*lambda1*lambda2)
    roots=np.roots([1.0,a,b,c])
    b14, b15, b16 = np.abs(roots)
    return (b1<=8*np.pi and b2<=8*np.pi and b3<=8*np.pi and b4<=8*np.pi and b5<=8*np.pi and b6<=8*np.pi and b7<=8*np.pi and b8<=8*np.pi and b9<=8*np.pi and b10<=8*np.pi and b11<=8*np.pi and b12<=8*np.pi and b13<=8*np.pi and b14<=8*np.pi and b15<=8*np.pi and b16<=8*np.pi)



def stability(blocks):
    minparblock = blocks["MINPAR"]
    lambda1= minparblock["lambda1Input"]
    lambda2= minparblock["lambda2Input"]
    lambda3= minparblock["lambda3Input"]
    lambda4= minparblock["lambda4Input"]
    lambda5= minparblock["lambda5Input"]
    lambdaphi= minparblock["lambdaphiInput"]
    lambdaetaphi= minparblock["lambdaetaphiInput"]
    lambdahphi= minparblock["lambdahphiInput"]

    rad12 = lambda1 * lambda2
    rad1phi = lambda1 * lambdaphi
    rad2phi = lambda2 * lambdaphi
    rad123 = lambda1 * lambda2 * lambdaphi

    if rad12 < 0 or rad1phi < 0 or rad2phi < 0 or rad123 < 0:
        return False

    sqrt12 = np.sqrt(rad12)
    sqrt1phi = np.sqrt(rad1phi)
    sqrt2phi = np.sqrt(rad2phi)
    sqrt123 = np.sqrt(rad123)

    if (lambda4-np.abs(lambda5))>= 0:
        c1 = lambda3 + sqrt12
        c4_head = sqrt123 + lambda3*np.sqrt(lambdaphi)
    else:
        c1 = lambda3 + lambda4 - np.abs(lambda5) + sqrt12
        c4_head = sqrt123 + (lambda3+lambda4-np.abs(lambda5))*np.sqrt(lambdaphi)

    c2 = lambdahphi + sqrt1phi
    c3 = lambdaetaphi + sqrt2phi

    if c1 <= 0 or c2 <= 0 or c3 <= 0:
        return False

    c4 = c4_head + lambdahphi*np.sqrt(lambda2) + lambdaetaphi*np.sqrt(lambda1) + np.sqrt(2*c1*c2*c3)

    return (np.isfinite(c4) and c4 > 0)

def majorana_ordering(blocks):
    MNBlock=blocks["MNIN"]
    mN1=MNBlock["Mn(1,1)"]
    mN2=MNBlock["Mn(2,2)"]
    mN3=MNBlock["Mn(3,3)"]
    return (mN1<mN2 and mN2<mN3) 

def fine_tuning(blocks):
    other=blocks["OTHER"]
    massblock=blocks["MASS"]
    minparblock = blocks["MINPAR"]
    mH=massblock["hh"]
    tolerance=other["epsilon"]
    muvalue=minparblock["muInput"]

    return(np.abs(muvalue)<(4*np.pi*tolerance*mH))

def neutrino_masses(blocks):
    massblock=blocks["MASS"]
    mnu1=massblock["Fv_1"]
    mnu2=massblock["Fv_2"]
    mnu3=massblock["Fv_3"]
    return( mnu1<2.8e-11 and
            mnu1+mnu2+mnu3<1.15e-10)

def LFV_constraints(blocks):
    lfv_block=blocks["FlavorKitLFV"]
    BR_mu_e_gamma=float(lfv_block["BR(mu->e gamma)"])
    return (BR_mu_e_gamma<3.1e-13)

def only_fermionDM(blocks):
    massblock=blocks["MASS"]
    mN1= np.abs(massblock["Fn_1"])
    metaI= np.abs(massblock["etI"])
    metaR= np.abs(massblock["etR"])
    mhh1= massblock["hhp_1"]
    mhh2= massblock["hhp_2"]
    
    return( mN1>0 and
    mN1<metaI and
    mN1<metaR and
    mN1<mhh1 and
    mN1<mhh2 )

def any_DM(blocks):
    massblock=blocks["MASS"]
    mN1= np.abs(massblock["Fn_1"])
    metaI= np.abs(massblock["etI"])
    metaR= np.abs(massblock["etR"])
    mhh1= massblock["hhp_1"]
    mhh2= massblock["hhp_2"]
    if mN1 < metaI and mN1 < metaR and mN1 < mhh1 and mN1 < mhh2:
        return True
    # elif metaI < mN1 and metaI < metaR and metaI < mhh1 and metaI < mhh2:
    #     return True
    else:
        return False
        

def R_gamma_gamma(blocks):
    decayloopblock=blocks["DECAY1L 25"]
    BR_gammagamma_SM=2.5e-3
    BR_gammagamma_loop=decayloopblock["BR(hh -> VP VP )"]
    R_gamma_gamma=BR_gammagamma_loop/BR_gammagamma_SM
    return (R_gamma_gamma<1.17 and R_gamma_gamma>0.99)

def R_mu_mu(blocks):
    decayloopblock=blocks["DECAY1L 25"]
    BR_mumu_SM=np.random.uniform(1.3e-4, 3.9e-4)  # SM value with uncertainty
    BR_mumu_loop=decayloopblock["BR(hh -> Fe_2^* Fe_2 )"]
    R_mu_mu=BR_mumu_loop/BR_mumu_SM
    return (R_mu_mu>0.69 and R_mu_mu<1.7)

def s_t_u_parameters(blocks):
    low_energy_block=blocks["SPhenoLowEnergy"]
    S=float(low_energy_block["S-parameter (1-loop BSM)"])
    T=float(low_energy_block["T-parameter (1-loop BSM)"])
    U=float(low_energy_block["U-parameter (1-loop BSM)"])
    return (S>(-0.01-0.1)and S<(-0.01+0.1) and T>(0.03-0.12) and T<(0.03+0.12)and U>(0.02-0.11) and U<(0.02+0.11))

def only_good_relic(blocks):
    micromegas_block=blocks["MICROMEGAS"]
    omegah2=micromegas_block["Omega h^2 (Dark matter relic density)"]
    return (omegah2<=0.12+0.036 and omegah2>0.0)

def any_relic(blocks):
    micromegas_block=blocks["MICROMEGAS"]
    omegah2=micromegas_block["Omega h^2 (Dark matter relic density)"]
    return (omegah2>0.0)


def direct_detection(blocks):
    proton_mass=0.9382720813 #GeV
    mass_n1=abs(float(blocks["MASS"]["Fn_1"]))
    mass_hhpp1=abs(float(blocks["MASS"]["hhp_1"]))
    mass_hhpp2=abs(float(blocks["MASS"]["hhp_2"]))
    mass_etaI=abs(float(blocks["MASS"]["etI"]))

    lambda3=float(blocks["HDM"]["lam3"])
    lambda4=float(blocks["HDM"]["lam4"])
    lambda5=float(blocks["HDM"]["lam5"])
    tricoup=float(blocks["HDM"]["mu"])

    lamhp=float(blocks["HDM"]["lamHp"])
    vev=246.0
    mu_et2=float(blocks["HDM"]["mEt2"])
    mu_phi2=float(blocks["HDM"]["mphi2"])

    m_phi_tilde2=mu_phi2+0.5*lamhp*(vev**2)
    m_eta_tilde2=mu_et2+0.5*(lambda3)*(vev**2)

    higgs_mass=abs(float(blocks["MASS"]["hh"]))

    tan2mix=(np.sqrt(2)*tricoup*vev)/(m_eta_tilde2-m_phi_tilde2)
    mix_angle=0.5*np.arctan(tan2mix)

    y_11_real=float(blocks["yN"]["Real(yN(1,1),dp)"])
    y_12_real=float(blocks["yN"]["Real(yN(1,2),dp)"])
    y_13_real=float(blocks["yN"]["Real(yN(1,3),dp)"])

    y1=np.sqrt(y_11_real**2+y_12_real**2+y_13_real**2)
    form_factor=0.3

    mu_N=(proton_mass*mass_n1)/(proton_mass+mass_n1)

    loop=(-1*(y1**2))/(16*(np.pi**2)*mass_n1*(higgs_mass**2))*((np.sin(mix_angle)**2)*lambda3*G1_function((mass_n1**2)/(mass_hhpp1**2))+(np.cos(mix_angle)**2)*lambda3*G1_function((mass_n1**2)/(mass_hhpp2**2))+((np.sin(2*mix_angle))**2)*lambda3*((mass_n1/mass_hhpp1)*G1_function((mass_n1**2)/(mass_hhpp1**2))*(1/((mass_n1/mass_hhpp1)-(mass_n1/mass_hhpp2))) - (mass_n1/mass_hhpp2)*G1_function((mass_n1**2)/(mass_hhpp2**2))) +(0.5*(lambda3+lambda4+lambda5)*G1_function((mass_n1**2)/(mass_etaI**2))))
    sigma_SI=4*(mu_N**2)*(form_factor**2)*(loop**2)*(1/np.pi)
    dd_xs= sigma_SI*0.389379e-27 #cm^2

    return (dd_xs)

def dd_conditional(blocks):
    massblock=blocks["MASS"]
    mN1= np.abs(float(massblock["Fn_1"]))
    metaI= np.abs(float(massblock["etI"]))
    mhh1= np.abs(float(massblock["hhp_1"]))
    mhh2= np.abs(float(massblock["hhp_2"]))
    if mN1 < metaI and mN1 < mhh1 and mN1 < mhh2:
        try:
            return direct_detection(blocks)
        except Exception:
            try:
                return blocks["MICROMEGAS"]["neutron SI [cm^2]"]
            except Exception:
                return np.nan
    if metaI < mN1 and metaI < mhh1 and metaI < mhh2:
        try:
            return blocks["MICROMEGAS"]["neutron SI [cm^2]"]
        except Exception:
            return np.nan

    try:
        return blocks["MICROMEGAS"]["neutron SI [cm^2]"]
    except Exception:
        return np.nan

#constraints for DD and ID

lz_data=pd.read_csv('/home/gardila/Implementations_ScotoModels/LZ_2025.csv', delimiter=';')
mass_lz=lz_data.iloc[:,0]
dd_xs_lz=lz_data.iloc[:,1]
interpolator_lz=scp.interpolate.interp1d(mass_lz, dd_xs_lz, kind='linear', fill_value="extrapolate")

fermi_data=pd.read_csv('/home/gardila/Implementations_ScotoModels/Fermi_data.csv', delimiter=',')
mass_fermi=fermi_data.iloc[:,0]
id_xs_fermi=fermi_data.iloc[:,1]
interpolator_fermi=scp.interpolate.interp1d(mass_fermi, id_xs_fermi, kind='linear', fill_value="extrapolate")

panda_data=pd.read_csv('/home/gardila/Implementations_ScotoModels/PandaX-4T_2025.csv')
mass_panda=panda_data.iloc[:,0]
dd_xs_panda=panda_data.iloc[:,1]
interpolator_panda=scp.interpolate.interp1d(mass_panda, dd_xs_panda, kind='linear', fill_value="extrapolate")


def direct_detection_constraints(blocks):
    mass_n1=abs(float(blocks["MASS"]["Fn_1"]))
    mass_etaI=abs(float(blocks["MASS"]["etI"]))
    dm_relic=float(blocks["MICROMEGAS"]["Omega h^2 (Dark matter relic density)"])
    if mass_n1<mass_etaI:
        dd_xs=blocks["DIRECT_DETECTION"]["neutron_SI"]
        dd_xs_scaled=dd_xs*(dm_relic/0.12)
    else:
        dd_xs=blocks["MICROMEGAS"]["neutron SI [cm^2]"]
        dd_xs_scaled=dd_xs*(dm_relic/0.12)

    mdm=min(mass_n1, mass_etaI)
    limit_lz=interpolator_lz(mdm)
    return (dd_xs_scaled<limit_lz)

def indirect_detection_constraints(blocks):
    mass_n1=abs(float(blocks["MASS"]["Fn_1"]))
    mass_etaI=abs(float(blocks["MASS"]["etI"]))
    dm_relic=float(blocks["MICROMEGAS"]["Omega h^2 (Dark matter relic density)"])
    if mass_n1<mass_etaI:
        id_xs=blocks["MICROMEGAS"]["sigma_v [cm^3/s] (indirect detection)"]
        id_xs_scaled=id_xs*(dm_relic/0.12)**2
    else:
        id_xs=blocks["MICROMEGAS"]["sigma_v [cm^3/s] (indirect detection)"]
        id_xs_scaled=id_xs*(dm_relic/0.12)**2

    mdm=min(mass_n1, mass_etaI)
    limit_fermi=interpolator_fermi(mdm)
    return (id_xs_scaled<limit_fermi)
    
    

def compressed_mass(blocks):
    massn1=abs(float(blocks["MASS"]["Fn_1"]))
    metaR=abs(float(blocks["MASS"]["etR"]))
    return(np.abs(massn1-metaR)<50)

def massive_etap1(blocks):
    mass_block=blocks["MASS"]
    mass_etap1=abs(float(mass_block["hhp_1"]))
    mass_etaI=abs(float(mass_block["etI"]))
    mass_vwp=abs(float(mass_block["VWp"]))
    return(mass_etap1>mass_etaI)

constraints_before_sp=[uni_per_natu_potentialparams, 
                       uni_per_natu_yukawas, real_unitarity, stability,
                        majorana_ordering]
#constraints_after_sp=[fine_tuning,                     neutrino_masses,LFV_constraints, any_DM]

constraints_after_sp= [fine_tuning, neutrino_masses, massive_etap1, LFV_constraints]

parameters_dictionary={
    "MINPAR":{
        #"mEt2Input":[2.5e3, 3e7],
        #"mEt2Input":[4.9e5, 3e7],
        #"mphi2Input":[4.9e5, 3e7],
        "mEt2Input":[2.5e3, 2.5e5],
        "mphi2Input":[2.5e3, 2.5e5],
        "lambda1Input":lambda_1fixed,
        "lambda2Input":[0, 4*np.pi],
        "lambda3Input":[0, 4*np.pi],
        "lambda4Input":[-4*np.pi, 4*np.pi],
        "lambda5Input":[1e-9, 1],
        "lambdaphiInput":[0, 4*np.pi],
        "lambdaetaphiInput":[0, 4*np.pi],
        "lambdahphiInput":[0, 4*np.pi],
        "muInput":[0, 1500]
        #"muInput":[0, 500]
    },
    "MNIN":{
        "Mn(1,1)": [50,5000],
        #"Mn(1,1)": [50,140],
        "Mn(2,2)": [100,5000],
        "Mn(3,3)": [100,5000]
    },
    "KAPIN":{
        "ALL": kappa_calculator.kappa_calculator
    },
    "YNIN":{
        "ALL": casasibarra_charged.casas_ibarra
    },
    "OTHER":{
        "mH": 125.46,
        "epsilon": 1, # Fine-tuning parameter
        "v":246,
        "Nu_1M": [1e-32, 2e-11],  # Neutrino mass scale
        "k11":[0,4*np.pi],
        "k12":[0,4*np.pi],
        "k13":[0,4*np.pi],
        "k21":[0,4*np.pi],
        "k22":[0,4*np.pi],
        "k23":[0,4*np.pi],
        "k31":[0,4*np.pi],
        "k32":[0,4*np.pi],
        "k33":[0,4*np.pi],
        "theta11":[0,2*np.pi],
        "theta12":[0,2*np.pi],
        "theta13":[0,2*np.pi],
        "theta21":[0,2*np.pi],
        "theta22":[0,2*np.pi],
        "theta23":[0,2*np.pi],
        "theta31":[0,2*np.pi],
        "theta32":[0,2*np.pi],
        "theta33":[0,2*np.pi]
    }
}

data_experimental={
    "MASS":{
        "hh":"0.0",
        "Fn_1":"0.0",
        "Fn_2":"0.0",
        "Fn_3":"0.0",
        "Fv_1":"0.0",
        "Fv_2":"0.0",
        "Fv_3":"0.0",
        "etI":"0.0",
        "etR":"0.0",
        "hhp_1":"0.0",
        "hhp_2":"0.0"
    },
    "FlavorKitLFV":{
        "BR(mu->e gamma)":"0.0",
        "BR(tau->mu gamma)":"0.0",
        "BR(tau->3)"
    },
    "SPhenoLowEnergy":{
         "T-parameter (1-loop BSM)":"0.0",
         "S-parameter (1-loop BSM)":"0.0",
         "U-parameter (1-loop BSM)":"0.0"
     },
    "DECAY 25":{
        "WIDTH":[4.6e-3,2.6e-3],
        "BR(hh -> VP VP )":"0.0",
        "BR(hh -> Fe_2^* Fe_2 )":"0.0"
    },
    "DECAY1L 25":{
        "WIDTH":"0.0",
        "BR(hh -> VP VP )":"0.0",
        "BR(hh -> Fe_2^* Fe_2 )":"0.0"
    },

    "MICROMEGAS":{
        "Xf (Freeze-out temperature)":"0.0",  #Freeze-out temperature
        "Omega h^2 (Dark matter relic density)":"0.0",  #Dark matter relic density
        "sigma_v [cm^3/s] (indirect detection)":"0.0",  #Dark matter annihilation cross-section
        "neutron SI [cm^2]":"0.0",  #Neutron spin-independent cross-section
    },
    "HDM":{
        "lam3":"0.0",
        "lam4":"0.0",
        "lam5":"0.0",
        "mu":"0.0",
        "lamHp":"0.0",
        "mEt2":"0.0",
        "mphi2":"0.0"
    },
    "yN":{
        "Real(yN(1,1),dp)":"0.0",
        "Real(yN(1,2),dp)":"0.0",
        "Real(yN(1,3),dp)":"0.0"
    },
    "DIRECT_DETECTION":{
        "neutron_SI": dd_conditional,  #Neutron spin-independent cross-section
    }
}

spheno_exec_path="/home/gardila/SPheno-4.0.5/bin/SPhenoScotogenicChargedScalar"

spheno_input_path="/home/gardila/SPheno-4.0.5/ScotogenicChargedScalar/Input_Files/LesHouches.in.ScotogenicChargedScalar"

micromegas_exec_path="/home/gardila/micromegas_6.0.5/ScotogenicChargedScalar/CalcOmega_with_DDetection_MOv5_4"
#micromegas_exec_path="/home/gardila/micromegas_6.0.5/ScotogenicChargedScalar/CalcOmega_MOv5"

sampling= smmcmc(
    SphenoBlocksDict=parameters_dictionary,
    ExpectedDataDict=data_experimental,
    ConstraintsBeforeSPheno=constraints_before_sp,
    ConstraintsAfterSPheno=constraints_after_sp,
    SPhenoFilePath=spheno_exec_path,
    SPhenoInputFilePath=spheno_input_path,
    UseMicrOmegas=True,
    MicrOmegasFilePath=micromegas_exec_path,
    nWalkers=400,
    LikelihoodThreshold=0.9,
    AcceptedPoints=10,
    OutputMCMCfile="/home/gardila/Implementations_ScotoModels/Charged_Scalar/allDM_NegLam4_NoSTU.csv",
    Steps=None,
    Stretch=2,
    LogParameterization= True,
    StrictParametersRanges=True,
    WriteOnlyAccepted=True,
    #InitialPositionsFile="/home/gardila/Implementations_ScotoModels/Charged_Scalar/init_warmstart.csv"
)

sampling.run()





