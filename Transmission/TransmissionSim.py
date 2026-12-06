# -*- coding: utf-8 -*-
"""
Transmission simulator using Andes
"""
from datetime import datetime
import cmath
import json
import math
import re
import os
import sys
import time
import numpy as np
import helics as h
import opendssdirect as odd
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import andes
#For pandapower
from pandapower.auxiliary import *
import pandapower as pp
import pandapower.networks
import pandapower.topology
import pandapower.plotting
import pandapower.converter
import pandapower.estimation
import scipy.stats
import scipy.io as readmat
print("start tl")
start_time = time.time()

##################### First define a broker for total cosim ###########################
path_to_TransmissionSim = os.getcwd()
path_to_results = os.path.join(os.getcwd(), "..", "Results_figures")

helicsversion = h.helicsGetVersion()
print("Helics version = {}".format(helicsversion))
# start a broker inside the file
brokerinitstring = "-f 7 --name=mainbroker" # 3 is the number of federates connecting

# Create broker #
broker = h.helicsCreateBroker("zmq", "", brokerinitstring)
isconnected = h.helicsBrokerIsConnected(broker)
if isconnected == 1:
    print("Broker created and connected")

################# reading in config file ###########################################
print("reading json")
filename = "TransmissionSim.json"
with open(filename) as f:
    data = json.loads(f.read())
    federate_name = data["name"]
    total_time = data["total_time"]
    step_time = data["step_time"]
    subscriptions = data["subscriptions"]
    publications = data["publications"]
    simulation_step_time = data["simulation_step_time"]
    ACE_interval = data["ACE_interval"]
print("reading json okay!")
PUBLICATIONS = {}
SUBSCRIPTIONS = {}

########## Create federate ###############
 
# define federate information (configuration)
fedinfo = h.helicsCreateFederateInfo()

fedinitstring = "--broker=mainbroker --federates=1" # this string is for defining the core
h.helicsFederateInfoSetCoreName(fedinfo, f"{federate_name}") # define name
h.helicsFederateInfoSetCoreTypeFromString(fedinfo, "zmq") # core type
h.helicsFederateInfoSetCoreInitString(fedinfo, fedinitstring) # define number fo federate and tell the federate it is the main broker
h.helicsFederateInfoSetTimeProperty(fedinfo, h.helics_property_time_delta, 0.01)
#h.helicsFederateInfoSetLoggingLevel(fedinfo, 5)  # from loglevel in json

# create value federate based on federate info: this type of federate is used for exchange electrical information
fed = h.helicsCreateCombinationFederate(f"{federate_name}", fedinfo)
print(f"{federate_name}: Combination federate created", flush=True)

# ###################  initialize transmission systems #####################################
andes.main.config_logger(stream_level=20)

#ieee14 = andes.get_case('ieee14/ieee14_pvd1_2DistBus.xlsx')
#ieee14 = andes.get_case('ieee14/ieee14_pvd1_debug.xlsx')
#ss = andes.load(ieee14, setup=False, no_output=True)
# load case from the project folder

file_name = 'ieee14_pvd1_2DistBus.xlsx' # users please change this if you want
file_name1='case14new.mat'
file_name2='case14new_1.mat'
path_to_transmission_xlsx_folder = os.path.join(os.getcwd(), "network_model")
path_to_transmission_xlsx = os.path.join(path_to_transmission_xlsx_folder, file_name)


#for mat file
path_to_transmission_mat = os.path.join(path_to_transmission_xlsx_folder, file_name1)
path_to_transmission_mat_1 = os.path.join(path_to_transmission_xlsx_folder, file_name2)
matpower_matfile=readmat.loadmat(path_to_transmission_mat_1,struct_as_record=False,squeeze_me=True)
net = pp.converter.from_mpc(path_to_transmission_mat,f_hz=60,casename_mpc_file='ans')
testcase=matpower_matfile['ans']

g1=pp.create_sgen(net, 3, p_mw=5, q_mvar=0, min_p_mw=0, max_p_mw=5, min_q_mvar=-5, max_q_mvar=5, name='sgen1', controllable=True,index=0)
pp.create_poly_cost(net, g1, 'sgen', cp1_eur_per_mw=2,cp2_eur_per_mw=0.076)
g2=pp.create_sgen(net, 8, p_mw=5, q_mvar=0, min_p_mw=0, max_p_mw=5, min_q_mvar=-5, max_q_mvar=5, name='sgen2', controllable=True,index=1)
pp.create_poly_cost(net, g2, 'sgen', cp1_eur_per_mw=2,cp2_eur_per_mw=0.076)

ed_interval=300
consistent_random_object = np.random.RandomState(981)
load_timeseries = consistent_random_object.normal(1,0.0, int(total_time))
mppt_timeseries1 = consistent_random_object.normal(0.7, 0.05, [int(total_time),20])
mppt_current = np.ones(20)
DER_caps = np.ones(20)*0.009
#Code for initial dcopf#
import math
n_bus=len(testcase.bus) #Collecting bus number 
X=np.zeros((n_bus,n_bus)) #Defining a matrix to put impedances of branches
R=np.zeros((n_bus,n_bus))
u=np.zeros((n_bus,n_bus))
PLine_max=np.zeros((n_bus,n_bus))
beta=0.0056;alpha=0.1456;gamma=0.03; delta=0.03 #tunning factor for 14 bus
# Code to building X matrix of branch impedance
for i in range(0,n_bus):
    item_index_1=np.where(testcase.branch[:, 0]==i+1)[0].tolist()
    item_index_2=np.where(testcase.branch[:, 1]==i+1)[0].tolist()
    index_bus=item_index_1+item_index_2
#     print(item_index_1,item_index_2)
    nei_j1=[]
    nei_j2=[]
    for p in item_index_1:
            nei_j1.append(int(testcase.branch[p][1]))
    for q in item_index_2:
            nei_j2.append(int(testcase.branch[q][0]))
    nei_j=np.asarray(nei_j1+nei_j2)
    for m,n in zip(nei_j,index_bus):
        X[i][m-1]=testcase.branch[n][3]
        X[m-1][i]=testcase.branch[n][3]
        R[i][m-1]=testcase.branch[n][2]
        R[m-1][i]=testcase.branch[n][2]
        
#     for m,n in zip(nei_j,index_bus):
        PLine_max[i][m-1]=testcase.branch[n][5]/100
        PLine_max[m-1][i]=testcase.branch[n][5]/100
# print(R)        
# print(PLine_max)        
# print(X)
# Initializing initial Power, angles, at each bus
PG=np.zeros(n_bus)
theta=np.zeros(n_bus)
genbus_n=testcase.gen[:,0]
PGen_max=testcase.gen[:,8]/100
PGen_max[5]=np.average(mppt_timeseries1[0:ed_interval])*0.09 *0.985# to increase headroom 
PGen_max[6]=np.average(mppt_timeseries1[0:ed_interval])*0.09 *0.985
# print(genbus_n-1)
# a=testcase.gencost[:,4]
# b=testcase.gencost[:,5]
#Getting load at each bus
PL=testcase.bus[:,2]/100
PLine=np.zeros(len(testcase.bus))
print(sum(PL))
#Initialize initial incremental cost
lam=5*np.ones(n_bus)
a=np.zeros(len(genbus_n))
b=np.zeros(len(genbus_n))
z=0
#Collecting generator quadratic cost for each generator(have to reviewed for multi-generator bus)
for k in range(0,len(genbus_n)):
    
    a[k]=testcase.gencost[z,4]
    b[k]=testcase.gencost[z,5]
    z=z+1
t=0
#Starting main code for iteration

for i in range(0,12000):
    #Again getting index of neighboring bus
    for k in range(0,n_bus):
        item_index_1=np.where(testcase.branch[:, 0]==k+1)[0].tolist()
        item_index_2=np.where(testcase.branch[:, 1]==k+1)[0].tolist()
        index_bus=item_index_1+item_index_2
        
    #Finding Reference Bus
        ref=3
        ref_bus = testcase.bus[testcase.bus[:, 1] == ref, 0]
        theta[int(ref_bus[0]-1)]=0
    #Getting neighboring buses
        nei_j1=[]
        nei_j2=[]
        for p in item_index_1:
                nei_j1.append(int(testcase.branch[p][1]))
        for q in item_index_2:
                nei_j2.append(int(testcase.branch[q][0]))
        nei_j=np.asarray(nei_j1+nei_j2) #neighboring buses
#         print(nei_j)

#         Line Loss Calculation
        PLine[k]=0
        for j in nei_j:
#             print("neighbo",j)
            I_line=(theta[k]-theta[j-1])/X[k][j-1]
            
#             print(I_line)
#             print("resitannce",R[k][j-1])
            PLine[k]=I_line*I_line*R[k][j-1]*0.5+PLine[k]
#             print("Line loss",k,PLine[k])
        #Lamda update equation 
    
        lam[k]=lam[k]-beta*(sum((lam[k]/X[k][j-1]) for j in nei_j)-sum((lam[j-1]/X[k][j-1]) for j in nei_j)+\
                            sum((u[k][j-1]-u[j-1][k])/X[k][j-1] for j in nei_j))-\
                            alpha*(PG[k]-PLine[k]-PL[k]-sum((theta[k]-theta[j-1])/X[k][j-1] for j in nei_j))
        
        #Updating Generation only for Gen bus otherwise decalaring 0
        for j in nei_j:
#             print(PL_max[k][j-1])
            u[k][j-1]=u[k][j-1]-delta*(PLine_max[k][j-1]-(theta[k]-theta[j-1])/X[k][j-1])

            if u[k][j-1]<0:
                u[k][j-1]=0

        #Calculating Generation at each bus and applying generation limit
        PG[k]=0
        if k in genbus_n-1:
            gen_number =np.where(testcase.gen[:, 0]==k+1)[0].tolist()
            for t in gen_number:
                PG[k]=PG[k]+(lam[k]-b[t])/(2*a[t])/100
                if PG[k]>PGen_max[t]:
                    PG[k]=PGen_max[t]
        
#                 print(PG[k])
                t=t+1

            if PG[k]<0:
                PG[k]=0
        #if there is no generator in bus set the generation to zero
        else:
             PG[k]=0
       
        #Updaing theta angle
        theta[k]=theta[k]-gamma*(-PG[k]+PL[k]+PLine[k]+sum((theta[k]-theta[j-1])/X[k][j-1] for j in nei_j))
        
sum_gen=0
print(PG)

    
genbus_n=[int(i) for i in genbus_n]
for i in genbus_n:
    print(f"PG{[i]}={PG[i-1]}")
    sum_gen=sum_gen+PG[i-1]
print("total sum of power", round(sum_gen,4))


for i in range(0,n_bus):
        print(f"Theta[{i+1}] = {round(theta[i]*180/math.pi,5)}")

for i in range(0,len(testcase.branch)):
    node1=int(testcase.branch[i,0])
    node2=int(testcase.branch[i,1])
    print(f"PLine[{i}]= {round((theta[node1-1]-theta[node2-1])/X[node1-1][node2-1],4)}")
    
print("lamda",lam)
print("Total loss",sum_gen-sum(PL))

#End of code for initial dcopf

#Storing results of generator
PG_dcopf=[]
for i in genbus_n:
    PG_dcopf.append(PG[i-1])
print(PG_dcopf)



# load andes file here
andes.config_logger(stream_level=20)
ieee14 = andes.get_case(path_to_transmission_xlsx)
ss = andes.load(ieee14, setup=False, no_output=True)


for k in range(0,4):
    net.gen.max_p_mw[k]=PG_dcopf[k+1]*100*1.02 #gen set for ACOPF
#     initial_gen_min[k]= net.gen.min_p_mw[k-1]
for n in range(0,2):
    net.sgen.max_p_mw[n] = PG_dcopf[5+n]*100
print(net.gen.max_p_mw)
net.ext_grid.max_p_mw[0]=PG_dcopf[0]*100*1.02

#Run ACOPF intitally
pp.runopp(net, verbose=True, delta=1e-16)

#Run powerflow 
ss.setup()
ss.PQ.config.p2p = 1 
ss.PQ.config.q2q = 1
ss.PQ.config.p2z = 0
ss.PQ.config.q2z = 0

# turn off under-voltage PQ-to-Z conversion
ss.PQ.pq2z = 0

new_gen_setting = np.zeros(7)
pre_gen = np.zeros(7)
gen_buses = np.array(ss.PV.bus.v)
pv_shed_idx = ss.PV.find_idx(keys='bus', values=gen_buses)
new_gen = np.zeros(7)
net_bus_vm = np.zeros(6)
pv_p_new = np.zeros(6)
for i in range(0,4):
    new_gen[i+1]=net.res_gen.p_mw[i]/100  # gen set point for dynamic simulation
    pv_p_new[i] = net.res_gen.p_mw[i]/100 # gen set point for static initial power flow calculation
    net_bus_vm[i]= net.res_gen.vm_pu[i]    #Generation bus voltage magnitude set point
for i in range(0,2):
    new_gen[5+i]=net.res_sgen.p_mw[i]/100  # gen set point for dynamic simulation
    pv_p_new[4+i] = net.res_sgen.p_mw[i]/100 # gen set point for static initial power flow calculation
#     net_bus_vm[4+i]= net.res_gen.vm_pu[i]

slack_gen_buses = np.array(ss.Slack.bus.v)
slack_shed_idx = ss.Slack.find_idx(keys='bus', values=slack_gen_buses)
slack_gen=net.res_ext_grid.p_mw[0]/100
print(pv_p_new)
new_gen[0]= slack_gen
ss.PV.set(src='p0', idx=pv_shed_idx, attr='v', value=pv_p_new)
# ss.PV.set(src='v0', idx=pv_shed_idx, attr='v', value=net_bus_vm)

slack_gen_v=net.res_bus.vm_pu[0]
ss.Slack.set(src='p0', idx=slack_shed_idx, attr='v', value=slack_gen)
# ss.Slack.set(src='v0', idx=slack_shed_idx, attr='v', value=slack_gen_v)

ss.PFlow.run()
print(new_gen)
for k in range(7):
    pre_gen[k]=new_gen[k]
    new_gen_setting[k] = new_gen[k]
a=np.repeat((new_gen[5])/10,repeats=10)
b=np.repeat((new_gen[6])/10,repeats=10)
print(a,b)
PVD_set=np.concatenate([a,b])

#Inititalization of TDS
ss.TDS.init()
ss.TDS.criteria = 0

#Creating a function for distributed dcopf

#multi-genrator case
def dcopf(load_mult,pv_mult):
    print("load factor",load_mult)
    import math
    n_bus=len(testcase.bus) #Collecting bus number 
    X=np.zeros((n_bus,n_bus)) #Defining a matrix to put impedances of branches
    R=np.zeros((n_bus,n_bus))
    u=np.zeros((n_bus,n_bus))
    PLine_max=np.zeros((n_bus,n_bus))
    beta=0.0056;alpha=0.1456;gamma=0.03; delta=0.03 #tunning factor for 14 bus
    # Code to building X matrix of branch impedance
    for i in range(0,n_bus):
        item_index_1=np.where(testcase.branch[:, 0]==i+1)[0].tolist()
        item_index_2=np.where(testcase.branch[:, 1]==i+1)[0].tolist()
        index_bus=item_index_1+item_index_2
    #     print(item_index_1,item_index_2)
        nei_j1=[]
        nei_j2=[]
        for p in item_index_1:
                nei_j1.append(int(testcase.branch[p][1]))
        for q in item_index_2:
                nei_j2.append(int(testcase.branch[q][0]))
        nei_j=np.asarray(nei_j1+nei_j2)
        for m,n in zip(nei_j,index_bus):
            X[i][m-1]=testcase.branch[n][3]
            X[m-1][i]=testcase.branch[n][3]
            R[i][m-1]=testcase.branch[n][2]
            R[m-1][i]=testcase.branch[n][2]

    #     for m,n in zip(nei_j,index_bus):
            PLine_max[i][m-1]=testcase.branch[n][5]/100
            PLine_max[m-1][i]=testcase.branch[n][5]/100

    # Initializing initial Power, angles, at each bus
    PG=np.zeros(n_bus)
    theta=np.zeros(n_bus)
    genbus_n=testcase.gen[:,0]
    PGen_max=testcase.gen[:,8]/100 
    PGen_max=testcase.gen[:,8]/100 
    #pvfactor multipication
    PGen_max[5]=pv_mult*0.09*0.985
    PGen_max[6]=pv_mult*0.09*0.985
    #Getting load at each bus
    PL=testcase.bus[:,2]/100
    
    PL=load_mult*PL
    print("newpload",sum(PL))
    
    PLine=np.zeros(len(testcase.bus))
    #Initialize initial incremental cost
    lam=5*np.ones(n_bus)
    a=np.zeros(len(genbus_n))
    b=np.zeros(len(genbus_n))
    z=0
    #Collecting generator quadratic cost for each generator(have to reviewed for multi-generator bus)
    for k in range(0,len(genbus_n)):

        a[k]=testcase.gencost[z,4]
        b[k]=testcase.gencost[z,5]
        z=z+1
    t=0
    #Starting main code for iteration
    for i in range(0,12000):
        #Again getting index of neighboring bus
        for k in range(0,n_bus):
            item_index_1=np.where(testcase.branch[:, 0]==k+1)[0].tolist()
            item_index_2=np.where(testcase.branch[:, 1]==k+1)[0].tolist()
            index_bus=item_index_1+item_index_2

        #Finding Reference Bus
            ref=3
            ref_bus = testcase.bus[testcase.bus[:, 1] == ref, 0]
            theta[int(ref_bus[0]-1)]=0
        #Getting neighboring buses
            nei_j1=[]
            nei_j2=[]
            for p in item_index_1:
                    nei_j1.append(int(testcase.branch[p][1]))
            for q in item_index_2:
                    nei_j2.append(int(testcase.branch[q][0]))
            nei_j=np.asarray(nei_j1+nei_j2) #neighboring buses
    #         print(nei_j)

    #         Line Loss Calculation
            PLine[k]=0
            for j in nei_j:
    #             print("neighbo",j)
                I_line=(theta[k]-theta[j-1])/X[k][j-1]

    #             print(I_line)
    #             print("resitannce",R[k][j-1])
                PLine[k]=I_line*I_line*R[k][j-1]*0.5+PLine[k]
    #             print("Line loss",k,PLine[k])
            #Lamda update equation 

            lam[k]=lam[k]-beta*(sum((lam[k]/X[k][j-1]) for j in nei_j)-sum((lam[j-1]/X[k][j-1]) for j in nei_j)+\
                                sum((u[k][j-1]-u[j-1][k])/X[k][j-1] for j in nei_j))-\
                                alpha*(PG[k]-PLine[k]-PL[k]-sum((theta[k]-theta[j-1])/X[k][j-1] for j in nei_j))

            #Updating Generation only for Gen bus otherwise decalaring 0
            for j in nei_j:
    #             print(PL_max[k][j-1])
                u[k][j-1]=u[k][j-1]-delta*(PLine_max[k][j-1]-(theta[k]-theta[j-1])/X[k][j-1])

                if u[k][j-1]<0:
                    u[k][j-1]=0

            #Calculating Generation at each bus and applying generation limit
            PG[k]=0
            if k in genbus_n-1:
                gen_number =np.where(testcase.gen[:, 0]==k+1)[0].tolist()
                for t in gen_number:
                    PG[k]=PG[k]+(lam[k]-b[t])/(2*a[t])/100
                     #Introducing generator trip
                    PG[7]=0
                    if PG[k]>PGen_max[t]:
                        PG[k]=PGen_max[t]
                
    #                 print(PG[k])
                    t=t+1

                if PG[k]<0:
                    PG[k]=0
            #if there is no generator in bus set the generation to zero
            else:
                 PG[k]=0

            #Updaing theta angle
            theta[k]=theta[k]-gamma*(-PG[k]+PL[k]+PLine[k]+sum((theta[k]-theta[j-1])/X[k][j-1] for j in nei_j))



    sum_gen=0
    genbus_n=[int(i) for i in genbus_n]
    PG_dcopf=[]
    for i in genbus_n:
        PG_dcopf.append(PG[i-1])
#     print(PG_dcopf)
    return PG_dcopf


# define turbine gov AGC settings: find index and set value
tg_names = ss.TGOV1N.idx.v
tg_idx = ss.TGOV1N.find_idx(keys='idx', values=tg_names)
PVD_names = ss.PVD1.idx.v
PVD_AGC_idx = ss.PVD1.find_idx(keys='idx', values=PVD_names)
PVD_AGC_response = ss.PVD1.get(src='Pext', idx=PVD_AGC_idx, attr='v')
paux0_new1 =[0]# - ss.ACEc.ace.v*1/len(tg_idx)
paux0_new2=[0]
paux0_new3=[0]
paux0_new4=[0]
paux0_new5=[0]
paux0_new=paux0_new1+paux0_new2+paux0_new3+paux0_new4+paux0_new5
print("AGC response of each unit",paux0_new)
PVD_AGC_response = np.zeros(len(PVD_AGC_idx))
PVD_AGC_response1 = np.zeros(int(len(PVD_AGC_idx)/2))
PVD_AGC_response2 = np.zeros(int(len(PVD_AGC_idx)/2))
DER_Pmax_34Bus_np = None
DER_Pmax_8500Node_np = None

# record the initial system load
shed_buses = ss.PQ.bus.v
pq_shed_idx = ss.PQ.find_idx(keys='bus', values=shed_buses)
pq_p = ss.PQ.get(src='Ppf', idx=pq_shed_idx, attr='v')

# record DER output: TODO
#ss.dae.ts.get_data([ss.PVD1.Ipout_y],a=[1,])*ss.dae.ts.get_data([ss.PVD1.v],a=[1,])*100
pvd1_current = ss.PVD1.Ipout_y.v
pvd1_voltage = ss.PVD1.v.v
pvd1_power = pvd1_current*pvd1_voltage # in 100 MW
DER_caps = np.ones(20)*0.009
# pq_p = array([0.217, 0.5  , 0.478, 0.076, 0.15 , 0.295, 0.09 , 0.035, 0.061,
#        0.135, 0.2  ]
# Sbase = 100 MW
# dae: differential–algebraic equation
# get the load time series randomly choose
 # used to be 0.02
#Load_timeseries_df = pd.DataFrame(load_timeseries)
# register the publication
for k, v in publications.items():
    pub = h.helicsFederateRegisterGlobalTypePublication(fed, v['topic'], v['type'], "") # register to helics
    PUBLICATIONS[k] = pub # store the HELICS object

for k, v in subscriptions.items():
    sub = h.helicsFederateRegisterSubscription(fed, v['topic'], "")
    SUBSCRIPTIONS[k] = sub  # store the HELICS object

epid1 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep1", "")
epid2 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep2", "")
epid3 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep3", "") #
epid4 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep4", "") # receive DER pmax from 34Bus
epid5 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep5", "") # receive DER pmax from 8500Node
# epid6 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep6", "") 
epid7 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep7", "") 
epid8 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep8", "") 
epid9 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep9", "") 


# filter_trans_id = h.helicsFederateRegisterFilter(fed, h.HELICS_FILTER_TYPE_DELAY, "filter1")
# h.helicsFilterAddDestinationTarget(filter_trans_id, federate_name+"_ep")
# h.helicsFilterSet(filter_trans_id, "delay", 0.1)

############### Entering Execution Mode ########################
h.helicsFederateEnterExecutingMode(fed)
print(f"{federate_name}: Entering execution mode", flush=True)

print(f"===========Start simulation==================")
mppt=1
#
current_time = 0
PVD_vsm_max_all = []
PVD_vsm_max = np.ones(20)*0.009
pvd1_power_all = []
pvd1_power = np.ones(20)*0.007
mppt_current_all=[]
PV_headroom_all=[]
Gov1=[]
Gov2=[]
Gov3=[]
Gov4=[]
Gov5=[]
PVD_AGC=[]
# total_time=300
Gen_ramp=20
#set new generation set point
solar_pv_buses = ss.PVD1.idx.v
pv_shed_idx = ss.PVD1.find_idx(keys='idx', values=solar_pv_buses)
tg_names = ss.TGOV1N.idx.v
tg_idx = ss.TGOV1N.find_idx(keys='idx', values=tg_names)
shed_buses = ss.PQ.bus.v
pq_shed_idx = ss.PQ.find_idx(keys='bus', values=shed_buses)
time_list =[]
agc_time_list=[]
ACOPF_setpoint=[]
DCOPF_setpoint=[]
PLoad_ref=testcase.bus[:,2]
reference_load = ss.PQ.get(src='Ppf', idx=pq_shed_idx, attr='v') #record reference load
TDS_solar=[]
pv_p_real_time = 0
TDS_PV_set=[]
DCOPF_PV_set=[]
ACOPF_PV_set=[]
PV_mppt_set=[]
paux0_total=0
Genramp_set=[]
for request_time in np.arange(0, total_time, simulation_step_time):
    while current_time < request_time:
        current_time = h.helicsFederateRequestTime(fed, request_time)
    time_list.append(current_time)
    print("=============================")
    print(f"request_time={request_time}")
    print(f"current_time={current_time}")
    # set power for all loads
    pq_p_new = pq_p * load_timeseries[int(current_time)]
    # ss.PQ.set(src='Ppf', idx=pq_shed_idx, attr='v', value=pq_p_new)
    # here set the power from distribution (bus index=4)
    for key, sub in SUBSCRIPTIONS.items():
        if subscriptions[key]['value']=='Powers': # power meaning it is for distribution systems
            if current_time % subscriptions[key]['sub_interval']<=1e-6:
                val = h.helicsInputGetComplex(sub) # val is P, Q
                bus_name = subscriptions[key]['element_name']
                bus_PQ_index = int(subscriptions[key]['bus_PQ_index'])

                P, Q = val.real,val.imag
                print("Received active power from {} at time {}: {} kw".format(key, current_time, P))
                print("Received reactive power (not use) from {} at time {}: {} kvar".format(key, current_time, Q))
                # convert to pu
                P = P/1e5
                Q = Q/1e5

            if current_time == 0:
                print("manually set up first step load bus P and Q")
                P = ss.PQ.p0.v[int(bus_PQ_index)]
                Q = 0

            ss.PQ.set(src='Ppf', idx=pq_shed_idx[int(bus_PQ_index)], attr='v', value=P) # set load as P
            #print(f"total_bus_load = {ss.PQ.p0.v}")

    # while h.helicsEndpointHasMessage(epid1): # epid1 from thermal control
        # m = h.helicsEndpointGetMessage(epid1)
        # message = json.loads(m.data)
        # paux0_new1 = message
        # #print(f"type(message)={type(message)}")
        # print(f"Received paux0_new = {paux0_new1} from thermal_controller at time {current_time}.")
    while h.helicsEndpointHasMessage(epid2):
        m = h.helicsEndpointGetMessage(epid2)
        message = json.loads(m.data)
        PVD_AGC_response1 = message
        print(f"Received PVD_AGC_response1 = {PVD_AGC_response1} from Aggregator_DER_34Bus at time {current_time}.")

    while h.helicsEndpointHasMessage(epid3):
        m = h.helicsEndpointGetMessage(epid3)
        message = json.loads(m.data)
        PVD_AGC_response2 = message
        print(f"Received PVD_AGC_response2 = {PVD_AGC_response2} from Aggregator_DER_8500Node at time {current_time}.")

    while h.helicsEndpointHasMessage(epid4):
        m = h.helicsEndpointGetMessage(epid4)
        message = json.loads(m.data)
        DER_Pmax_34Bus = message
        print(f"Received DER_Pmax_34Bus = {DER_Pmax_34Bus} from Aggregator_DER_34Bus at time {current_time}.")
        DER_Pmax_34Bus_np = DER_Pmax_34Bus

    while h.helicsEndpointHasMessage(epid5):
        m = h.helicsEndpointGetMessage(epid5)
        message = json.loads(m.data)
        DER_Pmax_8500Node = message
        print(f"Received DER_Pmax_8500Node = {DER_Pmax_8500Node} from Aggregator_DER_8500Node at time {current_time}.")
        DER_Pmax_8500Node_np = DER_Pmax_8500Node
        
    # while h.helicsEndpointHasMessage(epid6): # epid1 from thermal control
        # m = h.helicsEndpointGetMessage(epid6)
        # message = json.loads(m.data)
        # paux0_new2 = message
        # #print(f"type(message)={type(message)}")
        # print(f"Received paux0_new2 = {paux0_new2} from thermal_controller at time {current_time}.")
    
    while h.helicsEndpointHasMessage(epid7): # epid1 from thermal control
        m = h.helicsEndpointGetMessage(epid7)
        message = json.loads(m.data)
        paux0_total=message[1]
        paux0_new3 = [message[0]]
        #print(f"type(message)={type(message)}")
        print(f"Received paux0_new3 = {paux0_new3} from thermal_controller at time {current_time}.")
    
    while h.helicsEndpointHasMessage(epid8): # epid1 from thermal control
        m = h.helicsEndpointGetMessage(epid8)
        message = json.loads(m.data)
        paux0_new4 = message
        #print(f"type(message)={type(message)}")
        print(f"Received paux0_new4 = {paux0_new4} from thermal_controller at time {current_time}.")
    
    while h.helicsEndpointHasMessage(epid9): # epid1 from thermal control
        m = h.helicsEndpointGetMessage(epid9)
        message = json.loads(m.data)
        paux0_new2 = message
        #print(f"type(message)={type(message)}")
        print(f"Received paux0_new5 = {paux0_new5} from thermal_controller at time {current_time}.")
    #Data Correcting for occasional mismatch
    KI=0.18
    if (current_time-0.5) % 4<=1e-6 and current_time>0:
        Gov1.append(paux0_new1[0])
        Gov2.append(paux0_new2[0])
        Gov3.append(paux0_new3[0])
        Gov4.append(paux0_new4[0])
        Gov5.append(paux0_new5[0])
    print("PAUX TOTAL",paux0_total)
    print("The governer values",Gov3)
    # print("The governer values",Gov2)
    paux0_new=paux0_new1+paux0_new2+paux0_new3+paux0_new4+paux0_new5 #disable agc
    # paux0_new=[0,0,0,0,0]
    print(type(paux0_new))
    print("Adding input from controllers",paux0_new)
    PVD_AGC_response = np.concatenate([PVD_AGC_response1, PVD_AGC_response2])
    print("Total PVD AGC response",PVD_AGC_response )
    print("Resulted PAUX TOTAL",sum(paux0_new)+sum( PVD_AGC_response))
    # # Added code for scaling 
    if (sum(paux0_new)+sum( PVD_AGC_response))>0 and abs(sum(paux0_new)+sum( PVD_AGC_response)-paux0_total)>0.05:
        scale_factor=paux0_total/(sum(paux0_new)+sum( PVD_AGC_response))
        # scale_factor=1
        paux0_new=np.array(paux0_new)*scale_factor
        PVD_AGC_response=PVD_AGC_response*scale_factor
        if paux0_total<0.1:
            scale_factor=1
        if (sum(paux0_new)+sum( PVD_AGC_response))<0.1:
            scale_factor=1
        print("SCALE FACTOR",scale_factor)
    if (current_time-0.5) % 4 <= 1e-6 and current_time>0:
        PVD_AGC.append(PVD_AGC_response)
    mppt_current = mppt_timeseries1[int(current_time), :]
    if DER_Pmax_34Bus_np is not None and DER_Pmax_8500Node_np is not None:
        PVD_vsm_max = np.concatenate([DER_Pmax_34Bus_np, DER_Pmax_8500Node_np])
        #mppt_current = mppt_timeseries[int(current_time),:]

    PVD_mppt_new = np.minimum(DER_caps*mppt_current, PVD_vsm_max)
    mppt_current=PVD_mppt_new
    print("PVD mppt new",PVD_mppt_new)
    #print(f"DER_caps*mppt_current={DER_caps*mppt_current}")
    #print(f"PVD_vsm_max = {PVD_vsm_max}")
    # if (PVD_mppt_new <= DER_caps*mppt_current).all() and (PVD_mppt_new <= PVD_vsm_max).all():
    #     print('the minimum is correct!')
    # else:
    #     print('the minimum is wrong!')

    #print(f"PVD_mppt_new={PVD_mppt_new}")
    # ss.PVD1.set(src='pmx', idx=PVD_AGC_idx, attr='v', value=PVD_mppt_new)
    # the AGC response should stay below the Pmax: should set the andes varibles pmax for PVD1
    # the AGC response should stay below the Pmax: should set the andes varibles pmax for PVD1
    #print(f"PVD_AGC_response={PVD_AGC_response}")

    # ss.PVD1.set(src='Pext0', idx=PVD_AGC_idx, attr='v', value=PVD_AGC_response) #turning off PVD agc response
    # start the dynamic simulation
    #print(f"ss.PVD1.pmx.v={ss.PVD1.pmx.v}")
    
    if current_time>0 and current_time%ed_interval<= 1e-6:
        i=current_time
        # time_list.append(i)
        print(i)  
        
        for k in range(0,7):
            pre_gen[k]=new_gen[k]
    # obtain the initial power point from dynamic simulation 
        pv_factor=np.average(mppt_timeseries1[int(i):int(i)+ed_interval])      
        load_factor=np.average(load_timeseries[int(i):int(i)+ed_interval])
        # if current_time<300:
            # load_factor=1.10
        # if 600>current_time>=300:
            # load_factor=0.90
        # if 900>current_time>=600:
            # load_factor=1.125
        # if 1200>current_time>=900:
            # load_factor=0.875
        # if 1500>current_time>=1200:
            # load_factor=1.15
        # if 1800>=current_time>=1500:
            # load_factor=0.85            
        net.load.p_mw=reference_load*100*load_factor
#         print('PVFactor',pv_factor)
        PG_dcopf=dcopf(load_factor,pv_factor)
        print("DCopfset point", PG_dcopf)
        
        for k in range(0,4):
            net.gen.max_p_mw[k]=PG_dcopf[k+1]*100*1.02 #gen set for ACOPF
#     initial_gen_min[k]= net.gen.min_p_mw[k-1]
#             print(net.gen.max_p_mw)
        net.ext_grid.max_p_mw[0]=PG_dcopf[0]*100*1.02
        
        for n in range(0,2):
            net.sgen.max_p_mw[n]=PG_dcopf[5+n]*100

#         print("max generation point for opp",net.gen.max_p_mw)

        pp.runopp(net, verbose=True, delta=1e-10)
    

        for k in range(0,4):
            new_gen[k+1]=net.res_gen.p_mw[k]/100
        new_gen[0]=(net.res_ext_grid.p_mw[0])/100
        for n in range(0,2):
            new_gen[5+n]=net.res_sgen.p_mw[n]/100
        
        
    # if current_time>0 and current_time%4<= 1e-6:
        # #AGC response    
        # print("AGC Response from thermal and DERs",paux0_new,PVD_AGC_response)
        # ss.TurbineGov.set(src='paux0', idx=tg_idx, attr='v', value= paux0_new)
        
    for k in range(0,5):
        new_gen_setting[k] = new_gen_setting[k] +(new_gen[k]-pre_gen[k])*0.5*(1/ed_interval)
   
    for n in range(0,2):
        new_gen_setting[5+n]= new_gen_setting[5+n]+(new_gen[5+n]-pre_gen[5+n])*0.5*(1/ed_interval)
        
    Genramp_set.append(new_gen_setting.copy())
    PV_setpoint=np.concatenate([np.repeat((PG_dcopf[5])/10,repeats=10),np.repeat((PG_dcopf[6])/10,repeats=10)])   
    # mppt_current = mppt_timeseries1[int(current_time),:]
#     print(mppt_current)
#     print(DER_caps)
    pv_p_real_time = DER_caps*mppt_current 

    DCOPF_setpoint.append(PG_dcopf.copy())
    ACOPF_setpoint.append(new_gen.copy())
#     print("pregen setting",pre_gen)
#     print("newegen setting",new_gen)
    print("new_gen setting", new_gen_setting)
    # if current_time<300:
        # load_factor=1.10
    # if 600>current_time>=300:
        # load_factor=0.90
    # if 900>current_time>=600:
        # load_factor=1.125
    # if 1200>current_time>=900:
        # load_factor=0.875
    # if 1500>current_time>=1200:
        # load_factor=1.15
    # if 1800>=current_time>=1500:
        # load_factor=0.85   
    # pq_p_new=reference_load*load_factor
    pq_p_new=reference_load*load_timeseries[int(current_time)]
#     print("total load",sum(pq_p_new))
    PVD1_setpoint=np.concatenate([np.repeat((new_gen_setting[5])/10,repeats=10),np.repeat((new_gen_setting[6])/10,repeats=10)])
    ss.PQ.set(src='Ppf', idx=pq_shed_idx, attr='v', value=pq_p_new)
    print("PVD1_setpoint", PVD1_setpoint)
    ss.TurbineGov.set(src='pref0',idx=tg_idx, attr='v', value=new_gen_setting[0:5])
    ss.TurbineGov.set(src='paux0', idx=tg_idx, attr='v', value= paux0_new)
    print("AGC Response from thermal and DERs",paux0_new,PVD_AGC_response)
    print("The value of PVD setpoint")
    ss.PVD1.set(src='pref0', idx=pv_shed_idx, attr='v', value= PVD1_setpoint)
    ss.PVD1.set(src='Pext0', idx=PVD_AGC_idx, attr='v', value=PVD_AGC_response) 
    ss.PVD1.set(src='pmx', idx=pv_shed_idx, attr='v', value=PVD_mppt_new)
    print("PV realtime for mppt",pv_p_real_time)
    ss.TDS.config.tf = current_time + simulation_step_time
    ss.TDS.run()
    print("AGC PEXt",ss.TGOV1N.paux.v)
    pvd1_current = ss.PVD1.Ipout_y.v
    pvd1_voltage = ss.PVD1.v.v
    pvd1_power = pvd1_current * pvd1_voltage
    ACE = ss.ACEc.ace.v[0]
    # if current_time>0 and (current_time+simulation_step_time) % 1 <= 1e-6:
       
        # paux0_total=paux0_total - ACE * 1 * KI
        # print("PAUX TOTAL",paux0_total)
    
        # paux0_new=paux0_new1+paux0_new2+paux0_new3+paux0_new4+paux0_new5  

    print("pv power in array",pvd1_power)
    pvd1_power1=sum(pvd1_power[:10])
    pvd1_power2=sum(pvd1_power[10:])
    print("load factor",load_timeseries[int(current_time)])
    PV_power=np.array([pvd1_power1,pvd1_power2])
#     print("GEn power output",ss.GENROU.Pe.v)
#     print("Solar ouput",PV_power)
    TDS_solar.append(PV_power.copy())  
    TDS_PV_set.append(pvd1_power)
    DCOPF_PV_set.append(PV_setpoint)
    ACOPF_PV_set.append(PVD1_setpoint)
    PV_mppt_set.append(pv_p_real_time)
        
    temp_time=float(request_time)
    if temp_time%1==0:
        pv_instant=pvd1_current * pvd1_voltage
        # Total_pvheadroom=DER_caps-pv_instant #this was used for vsm
        Total_pvheadroom=PVD_mppt_new-pv_instant
        print("temp time", temp_time)
        print("total headroom power",Total_pvheadroom)
    # print(f"pvd1_power={pvd1_power}")
    # if (pvd1_power <= PVD_mppt_new).all():
    #     print('The output power is correct')
    # else:
    #     print('The output power is wrong')


    pvd1_power_34Bus = pvd1_power[:10]
    pvd1_power_8500Node = pvd1_power[10:]
    # send power to the aggregator and feeders
    h.helicsEndpointSendBytesTo(epid4, json.dumps(pvd1_power_34Bus.tolist()), "Aggregator_DER_34Bus_ep3")
    print(f'Sending to Aggregator_DER_34Bus_ep at time {current_time}: pvd1_power {pvd1_power_34Bus} 100 MW.')

    h.helicsEndpointSendBytesTo(epid5, json.dumps(pvd1_power_8500Node.tolist()), "Aggregator_DER_8500Node_ep3")
    print(f'Sending to Aggregator_DER_8500Node_ep at time {current_time}: pvd1_power {pvd1_power_8500Node} 100 MW.')

    pvd1_power_all.append(pvd1_power)
    mppt_current_all.append(mppt_current)
    PVD_vsm_max_all.append(PVD_vsm_max)
    if current_time==0:
        PV_headroom_all.append(Total_pvheadroom)
        agc_time_list.append(current_time)
        
    if (current_time+1) % 4 <= 1e-6:
        PV_headroom_all.append(Total_pvheadroom)
        agc_time_list.append(current_time+1)
    # every 0.5 s, set ACE signal through two endpoint
    #if current_time % ACE_interval < 1e-4: # reciving end will control this
    # send messages to Thermal controller
    # h.helicsEndpointSendBytesTo(epid1, json.dumps(ACE), "Controller_Thermal_ep")
    print(f'Sending to Controller_Thermal2_ep at time {current_time}: ACE {ACE} 100 MW.')
    # h.helicsEndpointSendBytesTo(epid1, json.dumps(ACE), "Controller_Thermal2_ep")
    h.helicsEndpointSendBytesTo(epid1, json.dumps(ACE), "Controller_Thermal3_ep")
    h.helicsEndpointSendBytesTo(epid1, json.dumps(ACE), "Controller_Thermal4_ep")
    h.helicsEndpointSendBytesTo(epid1, json.dumps(ACE), "Controller_Thermal5_ep")
    # send messages to DER aggregator
    h.helicsEndpointSendBytesTo(epid1, json.dumps(ACE), "Aggregator_DER_34Bus_ep1")
    print(f'Sending to Aggregator_DER_34Bus_ep at time {current_time}: ACE {ACE} 100 MW.')
    # send message to another DER aggregator
    h.helicsEndpointSendBytesTo(epid1, json.dumps(ACE), "Aggregator_DER_8500Node_ep1")
    print(f'Sending to Aggregator_DER_8500Node_ep at time {current_time}: ACE {ACE} 100 MW.')


    ## get the PUBLICATION OUT
    for key, pub in PUBLICATIONS.items():
        # get voltage and angle and publish
        if publications[key]['value']=='Voltage':
            bus_name = publications[key]['element_name']
            element_type = publications[key]['element_type']

            val1 = ss.Bus.v.v[int(bus_name)-1]
            val2 = ss.Bus.a.v[int(bus_name)-1]
            
            # decide when to publish based on pub_interval
            if current_time % publications[key]['pub_interval']<=1e-6:
                print("Sent voltage mag at time {}: {} pu from {} {}".format(current_time, val1, element_type, bus_name))
                print("Sent voltage ang at time {}: {} rad from {} {}".format(current_time, val2, element_type, bus_name))
               
                h.helicsPublicationPublishComplex(pub, val1, val2)
        if current_time%1==0 and current_time<=total_time-1:        
            if publications[key]['value']=='frequency':
                bus_name = publications[key]['element_name']
                element_type = publications[key]['element_type']
                print("Total MVA Capacity",ss.GENROU.Sn.v)
                print("Total power of each",ss.GENROU.Pe.v*100)
                val3_temp=np.hstack([ss.BusFreq.f.v,(ss.GENROU.Sn.v)-ss.GENROU.Pe.v*100]) #attaching headroom with frequency for publishing
                val4=np.hstack([val3_temp,Total_pvheadroom])
                val3 =  np.array_str(val4)
                # decide when to publish based on pub_interval
                if current_time % publications[key]['pub_interval']<=1e-6:
                    print("Sent frequency  and headroom at time {}: {} from {} {}".format(current_time, val3, element_type, bus_name))
                    h.helicsPublicationPublishString(pub,val3)
        
    # if dynamic simulation can't converge, terminate the simulation
    if ss.exit_code != 0:
        raise ValueError(current_time)
        
fig, (ax1, ax2, ax3, ax4) = plt.subplots(nrows=4, ncols=1, figsize=(11, 9))
ax1.plot(ss.dae.ts.t, ss.dae.ts.get_data([ss.ACEc.f])*60)
ax1.set_xlabel('Time (s)')
ax1.set_ylabel('Frequency (Hz)')

ax2.plot(ss.dae.ts.t, ss.dae.ts.get_data([ss.ACEc.ace])*100)
ax2.set_xlabel('Time (s)')
ax2.set_ylabel('ACE (MW)')

ax3.plot(ss.dae.ts.t, ss.dae.ts.get_data([ss.Bus.v],a=[0,3,8,]))
ax3.set_xlabel('Time (s)')
ax3.set_ylabel('Voltage (pu)')

ax4.plot(ss.dae.ts.t, 100*ss.dae.ts.get_data([ss.PVD1.Pext],a=[0,]))
ax4.set_xlabel('Time (s)')
ax4.set_ylabel('PVD1 AGC signal (MW)')
#plt.show()
now = datetime.now() # record the time
append_time = now.strftime("%m_%d_%Y_%H_%M_%S")
figure_name = "cosim_results_" + append_time + ".png"
fig.savefig(os.path.join(path_to_results, figure_name), dpi=300)

#ss.TDS.load_plotter()
#ss.TDS.plt.plot(ss.PVD1.Pext, a=(0,1,2,6),ytimes=100,ylabel='AGC signal (MW)')


results_time = {}
results_time['results_time']=append_time
with open('results_time.txt','w') as outfile:
    json.dump(results_time, outfile)

#ss.TDS.load_plotter()
#print(ss.dae.ts.y.shape)
#plot the system frequency
#ss.TDS.plt.plot(ss.ACEc.f, ytimes=60, ylabel='Frequency (Hz)')

# #plot the system ACE
#ss.TDS.plt.plot(ss.ACEc.ace, ytimes=100, ylabel='ACE (MW)')
#
# #plot the bus voltage magnitude
#ss.TDS.plt.plot(ss.Bus.v, a=(0, 1, 2, 6), ylabel='Voltage (p.u.)')
# # get all voltage and save

y_object = ss.dae.ts.y

dae_ts_y = ss.dae.ts.y[:, ss.Bus.v.a[3]]
#np.savetxt("dae_ts_y.csv", dae_ts_y, delimiter=",")
# after the loop
voltage_all = ss.dae.ts.y[:, ss.Bus.v.a]
voltage_PQ_3 = ss.dae.ts.y[:, ss.Bus.v.a[3]]
dae_time = ss.dae.ts.t
dae_frequency = ss.dae.ts.y[:, ss.ACEc.f.a]*60
dae_ACE = ss.dae.ts.y[:, ss.ACEc.ace.a]*100
temp_agc1=0
temp_agc2=0
for i in range(0,10):
    temp_agc1=temp_agc1+ss.dae.ts.get_data([ss.PVD1.Pext],a=[i,])*100
for i in range(10,20):
    temp_agc2= temp_agc2+ss.dae.ts.get_data([ss.PVD1.Pext],a=[i,])*100
dae_Pext_AGC=ss.dae.ts.get_data([ss.PVD1.Pext],a=[0,])*100
dae_Pext_AGC1 =temp_agc1 
dae_Pext_AGC2 =temp_agc2
dae_TGOV1N_AGC3 = ss.dae.ts.get_data([ss.TGOV1N.paux],a=[2,])*100
dae_TGOV1N_AGC4 = ss.dae.ts.get_data([ss.TGOV1N.paux],a=[3,])*100
dae_TGOV1N_AGC2 = ss.dae.ts.get_data([ss.TGOV1N.paux],a=[1,])*100
dae_DER_output = ss.dae.ts.get_data([ss.PVD1.Ipout_y],a=[0,])*ss.dae.ts.get_data([ss.PVD1.v],a=[0,])*100


#print(f"dae_Pext_AGC.shape={dae_Pext_AGC.shape}")
allbusindex = ss.Bus.v.a

freq_ACE_np = np.hstack([dae_time.reshape(dae_time.shape[0],1),dae_frequency, dae_ACE, dae_Pext_AGC,dae_Pext_AGC1,dae_Pext_AGC2, dae_TGOV1N_AGC3,dae_TGOV1N_AGC4,dae_TGOV1N_AGC2, dae_DER_output])

voltage_all_np = np.hstack([dae_time.reshape(dae_time.shape[0],1), voltage_all])

freq_ACE_df = pd.DataFrame(freq_ACE_np, columns=['time_s','frequency_Hz','ACE_MW', 'Pext_AGC', 'Pext_AGC1','Pext_AGC2','TGOV1N_AGC3','TGOV1N_AGC4','TGOV1N_AGC2', 'DER_output'])
voltage_all_df = pd.DataFrame(voltage_all_np, columns = ['time_s']+ list(allbusindex.astype(str)))

dae_PV_TDS=ss.dae.ts.get_data([ss.PVD1.Ipout_y])*ss.dae.ts.get_data([ss.PVD1.v])*100
PV_TDS_np=np.hstack([dae_time.reshape(dae_time.shape[0],1), dae_PV_TDS])
PV_TDS_df=pd.DataFrame(PV_TDS_np, columns = ['time_s']+ list(np.array(range(0,20)).astype(str)))

time_list_np = np.array(time_list).reshape(len(time_list),1)
agc_time_list_np=np.array(agc_time_list).reshape(len(agc_time_list),1)

#print(f"type(mppt_current_all)")
mppt_current_all_np = np.array(mppt_current_all)
PV_headroom_all_np = np.array(PV_headroom_all)
#print(f"shape={mppt_current_all_np.shape}")

mppt_np = np.hstack([time_list_np, \
                        np.array(mppt_current_all)])
                        

mppt_df = pd.DataFrame(mppt_np, columns = ['time_s']+ list(np.array(range(0,20)).astype(str)))

PV_headroom_np = np.hstack([agc_time_list_np, \
                        np.array(PV_headroom_all_np)])
                        

PV_headroom_df = pd.DataFrame(PV_headroom_np, columns = ['time_s']+ list(np.array(range(0,20)).astype(str)))


PVD_vsm_max_np = np.hstack([time_list_np, \
                        np.array(PVD_vsm_max_all)])

PVD_vsm_max_df = pd.DataFrame(PVD_vsm_max_np, columns = ['time_s']+ list(np.array(range(0,20)).astype(str)))


pvd1_power_np = np.hstack([time_list_np, \
                        np.array(pvd1_power_all)])

pvd1_power_df = pd.DataFrame(pvd1_power_np, columns = ['time_s']+ list(np.array(range(0,20)).astype(str)))
lst=[Gov1,Gov2,Gov3,Gov4,Gov5]
Govdata_df=pd.DataFrame(lst)
PVD_AGC_df=pd.DataFrame(PVD_AGC)
path_to_numerical_results = os.path.join(path_to_TransmissionSim,'simulation_results')
#Saving TDS power
allGenindex = ss.GENROU.a.a
print(allGenindex )
dae_time = ss.dae.ts.t
TDSpower_all = ss.dae.ts.y[:, ss.GENROU.Pe.a]
TDSpower_all_np = np.hstack([dae_time.reshape(dae_time.shape[0],1), TDSpower_all])
TDSpower_all_df = pd.DataFrame(TDSpower_all_np, columns = ['time_s']+ list(allGenindex.astype(str)))
TDSpower_all_df.to_csv(path_to_numerical_results + "\\TDSpower"+append_time+".csv")

allGenindex2=np.array([0,1,2,3,4,5,6])
#DCOPF set points
time_list_np = np.array(time_list).reshape(len(time_list),1)
DCOPF_np = np.hstack([time_list_np,np.array(DCOPF_setpoint)])
DCOPF_all_df = pd.DataFrame(DCOPF_np, columns = ['time_s']+ list(allGenindex2.astype(str)))
DCOPF_all_df.to_csv(path_to_numerical_results + "\\DCOPFpower"+append_time+".csv")

#Saving ACOPF set points
allGenindex2=np.array([0,1,2,3,4,5,6])
#print(ACOPF_setpoint)#
time_list_np = np.array(time_list).reshape(len(time_list),1)
ACOPF_np = np.hstack([time_list_np,np.array(ACOPF_setpoint)])
ACOPF_all_df = pd.DataFrame(ACOPF_np, columns = ['time_s']+ list(allGenindex2.astype(str)))
ACOPF_all_df.to_csv(path_to_numerical_results + "\\ACOPFpower"+append_time+".csv")

#Save ACOPF PVD set points
#print(ACOPF_PVDset)#
time_list_np = np.array(time_list).reshape(len(time_list),1)
ACOPF_PVDnp = np.hstack([time_list_np,np.array(ACOPF_PV_set)])
ACOPF_PVDall_df = pd.DataFrame(ACOPF_PVDnp, columns = ['time_s']+ list(np.array(range(0,20)).astype(str)))
ACOPF_PVDall_df.to_csv(path_to_numerical_results + "\\ACOPFPVDpower"+append_time+".csv")

#Save gen set points
time_list_np = np.array(time_list).reshape(len(time_list),1)
Genramp_setnp = np.hstack([time_list_np,np.array(Genramp_set)])
Genramp_setdf = pd.DataFrame(Genramp_setnp, columns = ['time_s']+ list(np.array(range(0,7)).astype(str)))
Genramp_setdf.to_csv(path_to_numerical_results + "\\Gensetting"+append_time+".csv")

# save two dataframe
freq_ACE_df.to_csv(path_to_numerical_results + "\\freq_ACE_df_"+append_time+".csv")

PV_TDS_df.to_csv(path_to_numerical_results + "\\PV_TDS_df_"+append_time+".csv")
voltage_all_df.to_csv(path_to_numerical_results + "\\voltage_all_df_"+append_time+".csv")
mppt_df.to_csv(path_to_numerical_results + "\\mppt_df_"+append_time+".csv")
PVD_vsm_max_df.to_csv(path_to_numerical_results + "\\PVD_vsm_max_df_"+append_time+".csv")
pvd1_power_df.to_csv(path_to_numerical_results + "\\pvd1_power_df_"+append_time+".csv")
Govdata_df.to_csv(path_to_numerical_results + "\\Participationfactor1_"+append_time+".csv")
PVD_AGC_df.to_csv(path_to_numerical_results + "\\Participationfactor2_"+append_time+".csv")
PV_headroom_df.to_csv(path_to_numerical_results + "\\PV_headroom_"+append_time+".csv")
# vsm, mppt, power output

#print(y_object.shape)
# path_to_results = "simulation_results"
# np.savetxt(path_to_results + "\\voltage_all_fault.csv", voltage_all, delimiter=",")
# np.savetxt(path_to_results + "\\voltage_PQ_3_fault.csv", voltage_PQ_3, delimiter=",")
# np.savetxt(path_to_results + "\\dae_time_fault.csv", dae_time, delimiter=",")
# np.savetxt(path_to_results + "\\dae_frequency_fault.csv", dae_frequency, delimiter=",")
# np.savetxt(path_to_results + "\\dae_ACE_fault.csv", dae_ACE, delimiter=",")

# np.savetxt(path_to_results + "\\voltage_all.csv", voltage_all, delimiter=",")
# np.savetxt(path_to_results + "\\voltage_PQ_3.csv", voltage_PQ_3, delimiter=",")
# np.savetxt(path_to_results + "\\dae_time.csv", dae_time, delimiter=",")
# np.savetxt(path_to_results + "\\dae_frequency.csv", dae_frequency, delimiter=",")
# np.savetxt(path_to_results + "\\dae_ACE.csv", dae_ACE, delimiter=",")
end_time = time.time()
time_passed = round(end_time-start_time,2) # in s
time_passed_s = time_passed % 60
time_passed_m = time_passed // 60
print(f"**********************************************")
print(f"Time passed {time_passed_m} min {time_passed_s} s.")
print(f"**********************************************")

# h.helicsFederateFinalize(fed)
# h.helicsFederateDisconnect(fed)
# print(f"{federate_name}: Federate finalized", flush=True)

# h.helicsFederateFree(fed)

# h.helicsCloseLibrary()
# print("Broker disconnected")
status = h.helicsFederateDisconnect(fed)
h.helicsFederateDestroy(fed)
print('Federate finalized')

