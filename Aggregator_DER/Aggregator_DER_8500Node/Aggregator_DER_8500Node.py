# -*- coding: utf-8 -*-
"""
Controller simulator
"""
from datetime import datetime
import cmath
import json
import math
import re
import os
import sys
import numpy as np
import helics as h
import opendssdirect as dss
from opendssdirect.utils import run_command

import csv
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

dir_to_Controller = os.getcwd()
print(f"python_dir={os.getcwd()}")
dir_to_project = os.path.join(dir_to_Controller,'..','..',)
dir_to_Algorithm = os.path.join(dir_to_project, 'Algorithm_utils')
sys.path.append(dir_to_Algorithm)
import vsm_utils

################# read in config file ###########################################
print("reading json")
filename = "Aggregator_DER_8500Node.json"
with open(filename) as f:
    data = json.loads(f.read())
    federate_name = data["name"]
    total_time = data["total_time"]
    simulation_step_time = data["simulation_step_time"]
    num_DER = data["num_DER"]
    subscriptions = data["subscriptions"]
print("reading json okay!")

################### create the federate info object ##################

PUBLICATIONS = {}
SUBSCRIPTIONS = {}
# define federate information (configuration)
fedinfo = h.helicsCreateFederateInfo() # initialization
h.helicsFederateInfoSetCoreName(fedinfo, f"{federate_name}") # define name
h.helicsFederateInfoSetCoreTypeFromString(fedinfo, "zmq") # core type:
h.helicsFederateInfoSetCoreInitString(fedinfo, "--federates=1") # define number of federate connect to this core
h.helicsFederateInfoSetTimeProperty(fedinfo, h.helics_property_time_delta, 0.01)

# create the value federate: this type of federate is used for exchange electrical information
fed = h.helicsCreateCombinationFederate(f"{federate_name}", fedinfo)
print(f"{federate_name}: Combination federate created", flush=True)

# register endpoints
epid1 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep1", "") # receive ACE
epid2 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep2", "") # receive vsm/send pvd1_power to feeder
epid3 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep3", "") # send DER pmax to transmission/receive pvd1 power output from transmission
epid4 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep4", "")
epid5 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep5", "")
epid6=  h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep6", "")
for k, v in subscriptions.items():
    sub = h.helicsFederateRegisterSubscription(fed, v["topic"], "")
    SUBSCRIPTIONS[k] = sub

h.helicsFederateEnterExecutingMode(fed)
print(f"{federate_name}: Entering execution mode", flush=True)
################### Now start executation ###################
vsm = None
allbusmagpu_base = None

scale = 0.295*100/5.72987
DER_caps = np.ones(num_DER)*900/scale # in kw
print(f"DER_caps is {DER_caps}")
current_time = 0
update_interval=0.1
PVD_AGC_response = 0
num_nodes = 8531
#index_DERs = np.arange(num_nodes-10, num_nodes, 1) # attach DER to the last 10 nodes
index_DERs = np.array([19, 291, 292, 293, 712, 713, 714, 1419, 1420, 1421])
pvd1_power = np.ones(10)*500/scale # initialize pvd1_power
KI=0.18 # was 0.2
time_list = []
agc_time_list=[]
PV_headroom_all=[]
DER_local_limit_from_vsm_list = []
total_DER_power_limit = 0
lam7_36=[]
for request_time in np.arange(0, total_time, simulation_step_time):
    while current_time < request_time:

        current_time = h.helicsFederateRequestTime(fed, request_time)

    print(f"current_time={current_time}")
    requestedtime=current_time+update_interval 
    converged = False
    # initialized ACE = 0
    if current_time == 0:
        ACE = 0

    # check message from transmission: get ACE
    while h.helicsEndpointHasMessage(epid1):
        m = h.helicsEndpointGetMessage(epid1)
        message = json.loads(m.data)
        ACE = message
        print(f"Received message at time {current_time}: ACE {message}")

    # check message from Distribution: get vsm
    while h.helicsEndpointHasMessage(epid2):
        m = h.helicsEndpointGetMessage(epid2)
        message = json.loads(m.data)
        vsm = np.array(message[0])
        allbusmagpu_base = np.array(message[1])
        print(f"Received message at time {current_time}: vsm {vsm[index_DERs,:]}")

    # check message from transmission: get DER_power output
    while h.helicsEndpointHasMessage(epid3):
        m = h.helicsEndpointGetMessage(epid3)
        message = json.loads(m.data)
        pvd1_power = np.array(message)*1e5/scale
        print(f"Received message at time {current_time}: pvd1_power {message} 100 MW")

    h.helicsEndpointSendBytesTo(epid2, json.dumps(pvd1_power.tolist()), "8500Node_ep")
    print(f"sending pvd1_power={pvd1_power} in kw to feeder 8500Node.")

    ##### use ACE calculate PVD AGC 2 ###########
    PVD_AGC_response = PVD_AGC_response - ACE*simulation_step_time*1*KI # this is vector
    print(f"PVD_AGC_response={PVD_AGC_response}")
    paux0_totalpv=PVD_AGC_response
    print("Total PVDAGC",paux0_totalpv)
    for key, sub in SUBSCRIPTIONS.items():
        if subscriptions[key]['value']=='frequency':
            if current_time % subscriptions[key]['sub_interval']<=1e-6:
                val = h.helicsInputGetString(sub) 
                bus_name = subscriptions[key]['element_name']
                temp_f=val.replace('[', '').replace(']', '') #REMOVING BIGBRACKETS
                f=np.fromstring(temp_f, dtype=float,sep=' ') #Converting back to numpy
                print(type(f))
                print(len(f))
                HR_PV2=f[22:32]
                print("DER2 headroom",HR_PV2)
                # if current_time>=1:
                    # print(f[2])
                print("Received frequency and headroom power from {} at time {}: {} Hz/MW".format(key, current_time, f))
    DER2_headroom=sum(HR_PV2)*100 #MW
    if DER2_headroom<(1e-08):
        DER2_headroom=0
    if current_time>0 and current_time % 4 <= 1e-6:
        k=1
        D=paux0_totalpv*100
        if current_time<=20:
            p7o=D/5
        else:
            p7o=3*D/5
        p7=0
        a=0.076
        b=2
        eps=0.029
        lam7=2*a*p7o+b
        Pdi7=0
        lam7=round(lam7,5)
        PL=np.array([lam7,Pdi7,p7])
        DG=1
        status=0
        CH_Req=0
        neigh=[6]
        PL=np.array([lam7,Pdi7,p7,DG,status,CH_Req])
        h.helicsEndpointSendBytesTo(epid4, json.dumps(PL.tolist()), "Aggregator_DER_34Bus_ep4")
        h.helicsEndpointSendBytesTo(epid5, json.dumps(PL.tolist()), "Controller_Thermal3_ep1") 
        
        
        while not converged:
   
            print("enter loop")        
            grantedtime, iterative_return = h.helicsFederateRequestTimeIterative(
                fed, requestedtime, h.helics_iteration_request_iterate_if_needed
            )
            print(grantedtime,iterative_return)
           
            if iterative_return == h.helics_iteration_result_next_step:
                break
            
           
            while h.helicsEndpointHasMessage(epid4):
                m = h.helicsEndpointGetMessage(epid4)
                message = json.loads(m.data)
                PL1=np.array(message)
                lam6=PL1[0]
                Pdi6=PL1[1]  
                DG6=PL1[3]
                S6=PL1[4]
                print(f"Received message at time {current_time}: lM6 {lam6}")
                # print(f"Received message at time {current_time}: Pdi6 {Pdi6}")
            
            while h.helicsEndpointHasMessage(epid6):
                m = h.helicsEndpointGetMessage(epid6)
                message = json.loads(m.data)
                PL4=np.array(message)
                lam4=PL4[0]
                Pdi4=PL4[1]  
                print(f"Received message at time {current_time}: lM4 {lam4}")
                print(f"Received message at time {current_time}: Pdi4 {Pdi4}")
            def check_convergence(k):
                if k>=350:
                
                    return True
                else:
                    return False
                            
            converged=check_convergence(k)
            print("print the value of k",k)   
            #Decide here for leadership role
            if current_time>20:
                if DG>DG6:
                    status=1
                    print(f"Leader selected at time {current_time}:LAM7")
                else:
                    print("Will be evaluated in post processing again")
                nei_status=[S6]           
                if all(element==0 for element in nei_status):
                    print("Round 2 needed \n")
                    if len(neigh)>1:
                        #Sends cluster head request
                        CH_Req=1
                elif all(element==1 and len(nei_status)>1 and status==0 for element in nei_status):
                    print("Round 2 needed \n")
                    status=1
                else:
                    print("Algorithm is complete")  
            if current_time==36:
                lam7_36.append(lam7)    
            if current_time<=20:
                if k>=5 and (k-5)%5==0:                    
                    lam7=(1/2)*(lam6+lam7)+eps*Pdi7
                    lam7=round(lam7,5)
                    print("Value of lam7",lam7)
                    p7=(lam7-b)/(2*a)
                    if D<0 and p7>0:
                        p7=0
                    if D>0 and p7<0:
                        p7=0
                    if p7>DER2_headroom:
                        p7=DER2_headroom
                    Pdi7=(1/2)*(Pdi6+Pdi7)-(p7-p7o)
                    p7o=p7
                    print("power",p7)
                    PL=np.array([lam7,Pdi7,p7,DG,status,CH_Req]) 
            
            if current_time>20:
                if k==10:
                    print("Cluster head status",status)
                    print("Neighbor's status",S6) 
                if k>=3 and (k-3)%3==0:
                    if k>=10:
                        lam7=(1/2)*(lam6+lam7)
                    lam7=round(lam7,5)
                    print("Value of lam7",lam7)
                    p7=(lam7-b)/(2*a)
                    if D<0 and p7>0:
                        p7=0
                    if D>0 and p7<0:
                        p7=0
                    if p7>DER2_headroom:
                        p7=DER2_headroom
                 
                    print("power",p7)
                    
                    PL=np.array([lam7,Pdi7,p7,DG,status,CH_Req])
                

            else:
                print("Don't calculate")
            
            if not converged:
                h.helicsEndpointSendBytesTo(epid4, json.dumps(PL.tolist()), "Aggregator_DER_34Bus_ep4")
                h.helicsEndpointSendBytesTo(epid5, json.dumps(PL.tolist()), "Controller_Thermal3_ep1")   
            else:
                print("Value of Power", p7)
                break
            
            k=k+1
    #Fair Splitting of AGC response among Each DER
    
    
    if current_time>0 and current_time % 4 <= 1e-6: # it was 4 sec
        agc_time_list.append(current_time)
        PV_headroom_all.append(HR_PV2)
        if p7<0:
            HR_PV2=[1/HR_PV2[i] for i in range(0,10)]
        for i in range(0,10):
            if HR_PV2[i]<(1e-08):
                HR_PV2[i]=0
        Upper_sum=sum(HR_PV2)
        Lower_sum=0
        Headroom_sum=Upper_sum-Lower_sum
        print("headroomsume",Headroom_sum)
        PVD_AGC_response2=list()
        for i in range(0,10):
            if Headroom_sum==0:
                temp_agc=0
            else:
                temp_agc=(p7/100)*(HR_PV2[i])/Headroom_sum
            PVD_AGC_response2.append(temp_agc)
        h.helicsEndpointSendBytesTo(epid1, json.dumps(PVD_AGC_response2), "TransmissionSim_ep3")
        print(f"sending PVD_AGC_response_8500Node={PVD_AGC_response2}")

    if current_time % 10 <= 1e-6:
        if vsm is not None and allbusmagpu_base is not None:
            # perform optimization
            DER_headroom_df, total_DER_headroom_limit = vsm_utils.get_DER_local_limit(vsm, DER_caps-pvd1_power, allbusmagpu_base)
            # get output headroom
            print(f"DER_limit_df={DER_headroom_df}")
            total_DER_power_limit = pvd1_power + np.array(DER_headroom_df.solution_value)

            # this DER_limit_df*scale should be sent to Transmission
            h.helicsEndpointSendBytesTo(epid3, json.dumps((total_DER_power_limit*scale/1e5).tolist()), "TransmissionSim_ep5")
            print(f"sending total_DER_power_limit={total_DER_power_limit}")

    DER_local_limit_from_vsm_list.append(total_DER_power_limit)

grantedtime = h.helicsFederateRequestTime(fed, h.HELICS_TIME_MAXTIME)
status = h.helicsFederateDisconnect(fed)
h.helicsFederateDestroy(fed)
print('Federate finalized')

DER_local_limit_from_vsm_df = pd.DataFrame()
DER_local_limit_from_vsm_df['time_s']=time_list
DER_local_limit_from_vsm_df['DER_local_limit_from_vsm'] =DER_local_limit_from_vsm_list
agc_time_list_np=np.array(agc_time_list).reshape(len(agc_time_list),1)
now = datetime.now() # record the time
append_time = now.strftime("%m_%d_%Y_%H_%M_%S")
dir_to_results = os.path.join(dir_to_Controller, "simulation_results")
DER_local_limit_from_vsm_df.to_csv(dir_to_results+'\\DER_local_limit_from_vsm_df_'+append_time+'.csv')
PV_headroom_all_np = np.array(PV_headroom_all)
PV_headroom_np = np.hstack([agc_time_list_np, \
                        np.array(PV_headroom_all_np)])
                        
PV_headroom_df = pd.DataFrame(PV_headroom_np, columns = ['time_s']+ list(np.array(range(0,10)).astype(str)))
PV_headroom_df.to_csv(dir_to_results+ "\\PV_headroom2_"+append_time+".csv")

# h.helicsFederateFinalize(fed)

# h.helicsFederateDisconnect(fed)
# h.helicsFederateFree(fed)
# h.helicsCloseLibrary()
# print("Federate finalized")

lam7_df=pd.DataFrame(lam7_36,columns=['lam7'])
lam7_df.to_csv(dir_to_Controller+ "\\iteration_lam7"+".csv")