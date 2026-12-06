# -*- coding: utf-8 -*-
"""
Controller simulator
"""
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

################# read in config file ###########################################
print("reading json")
filename = "Controller_Thermal3.json"
with open(filename) as f:
    data = json.loads(f.read())
    federate_name = data["name"]
    total_time = data["total_time"]
    simulation_step_time = data["simulation_step_time"]
    num_TurbineGov = data["num_TurbineGov"]
    subscriptions = data["subscriptions"]
    # publications = data["publications"]
    endpoints = data["endpoints"]
print("reading json okay!")
print(federate_name)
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
#import pdb;pdb.set_trace()
# define pub and sub through json
# for k, v in publications.items():
#     pub = h.helicsFederateRegisterTypePublication(fed, v["topic"], v["type"], "")
#     PUBLICATIONS[k] = pub
for k, v in subscriptions.items():
    sub = h.helicsFederateRegisterSubscription(fed, v["topic"], "")
    SUBSCRIPTIONS[k] = sub
# register endpoints
epid = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep", "") # receive ACE
epid1 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep1", "")# send or recive lamda
epid2 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep2", "")
epid3 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep3", "")# send or recive lamda
epid4 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep4", "")
# filter1_id = h.helicsFederateRegisterFilter(fed, h.HELICS_FILTER_TYPE_CUSTOM, "filter1")
# h.helicsFilterAddDestinationTarget(filter1_id, "TransmissionSim_ep1")

#h.helicsFilterSet(filter1_id, "delay", 0.1)

# define pub and sub directly:

h.helicsFederateEnterExecutingMode(fed)
print(f"{federate_name}: Entering execution mode", flush=True)

################### Now start executation ###################
update_interval=0.1
current_time = 0
paux0_new3 = np.zeros(num_TurbineGov )
paux0_total=0
p3=0
KI=0.18
lam3_36=[]
for request_time in np.arange(0, total_time, simulation_step_time):
    while current_time < request_time:
        current_time = h.helicsFederateRequestTime(fed, request_time)
    
    print(f"current_time={current_time}")
    print("update interval",update_interval)
    requestedtime=current_time+update_interval        
    converged = False
    # initialized ACE = 0
    if current_time == 0:
        ACE = 0

    # check message from transmission (ACE is float)
    while h.helicsEndpointHasMessage(epid):
        m = h.helicsEndpointGetMessage(epid)
        message = json.loads(m.data)
        ACE = message
        print(f"Received message at time {current_time}: ACE {ACE}")
    # TODO normal condition should be 0.18
    # paux0_new3 = paux0_new3 - ACE * simulation_step_time * 0.18* KI
    # # if current_time <= 5:
    # #     paux0_new = paux0_new - ACE*simulation_step_time*0.18*KI
    # # else:
    # #     paux0_new = paux0_new - ACE * simulation_step_time * 0.225 * KI

    # print(f"paux0_new3={paux0_new3}")
    # if current_time % 4 <= 1e-6: # it was 4 sec
        # h.helicsEndpointSendBytesTo(epid, json.dumps(paux0_new3.tolist()), "TransmissionSim_ep7")

        # print(f"sending {paux0_new3}")
    
    for key, sub in SUBSCRIPTIONS.items():
        if subscriptions[key]['value']=='frequency':
            if current_time % subscriptions[key]['sub_interval']<=1e-6:
                val = h.helicsInputGetString(sub) 
                bus_name = subscriptions[key]['element_name']
                temp_f=val.replace('[', '').replace(']', '') #REMOVING BIGBRACKETS
                f=np.fromstring(temp_f, dtype=float,sep=' ') #Converting back to numpy
                print(type(f))
                print(len(f))
                # if current_time>=1:
                    # print(f[2])
                print("Received frequency and headroom power from {} at time {}: {} Hz/MW".format(key, current_time, f))

    #Start of iteration for distributed control
    # h.helicsEndpointSendBytesTo(epid1, json.dumps(lam3), "Controller_Thermal2_ep2")
    #Start of iteration for distributed control
    paux0_total=paux0_total - ACE * simulation_step_time * 1 * KI
    # paux0_total=paux0_total - ACE * simulation_step_time * 1 * KI
    # ACE_integral[i] = ACE_integral[i-1] + ss.ACEc.ace.v
    # ACE_raw[i] = -(KP*ss.ACEc.ace.v + KI*ACE_integral[i])
    print("Value of paux0_total",paux0_total)
    
    
    if current_time>0 and current_time % 4 <= 1e-6:
        k=1
        D=paux0_total*100
        if current_time<=20:
            p3o=D/5
        else:
            p3o=2*D/5
        p3=0
        a=0.07
        b=3
        eps=0.029
        lam3=a*2*p3o+b
        temp=1
        Pdi1=0
        Pdi3=0
        # p4=0
        # p5=0
        # p6=0
        # p7=0
        lam3=round(lam3,5)
        
        PL=np.array([lam3,Pdi3])
        #degree information of each node
        DG=2
        neigh=[4,6]
        status=0
        CH_Req=0
        PL=np.array([lam3,Pdi3,p3,DG,status,CH_Req])
        while not converged:

                
            print("enter loop")        
            grantedtime, iterative_return = h.helicsFederateRequestTimeIterative(
                fed, requestedtime, h.helics_iteration_request_iterate_if_needed
            )
            print(grantedtime,iterative_return)
           
            if iterative_return == h.helics_iteration_result_next_step:
                break
            
           
            while h.helicsEndpointHasMessage(epid1):
                m = h.helicsEndpointGetMessage(epid1)
                message = json.loads(m.data)
                PL1=np.array(message)
                lam7=PL1[0]
                Pdi7=PL1[1]  
                p7=PL1[2]  
                print(f"Received message at time {current_time}: lM7 {lam7}")
                print(f"Received message at time {current_time}: p7 {p7}")
            while h.helicsEndpointHasMessage(epid2):
                m = h.helicsEndpointGetMessage(epid2)
                message = json.loads(m.data)
                PL4=np.array(message)
                lam4=PL4[0]
                Pdi4=PL4[1]
                p4=PL4[2]  
                DG4=PL4[3]
                S4=PL4[4]
                CH_Req4=PL4[5]
                print(f"Received message at time {current_time}: lM4 {lam4}")
                print(f"Received message at time {current_time}: P4 {p4}")
                print(f"Received message at time {current_time}: DG4 {DG4}")
                print(f"Received message at time {current_time}: S4 {S4}")
                print(f"Received message at time {current_time}: CH_Req4 {CH_Req4}")
            
            while h.helicsEndpointHasMessage(epid3):
                m = h.helicsEndpointGetMessage(epid3)
                message = json.loads(m.data)
                PL5=np.array(message)
                print(PL5)
                lam5=PL5[0]
                Pdi5=PL5[1]
                p5=PL5[2]  
                print(f"Received message at time {current_time}: lM5 {lam5}")
                print(f"Received message at time {current_time}: P5 {p5}")
            
            while h.helicsEndpointHasMessage(epid4):
                m = h.helicsEndpointGetMessage(epid4)
                message = json.loads(m.data)
                PL6=np.array(message)
                lam6=PL6[0]
                Pdi6=PL6[1]
                p6=PL6[2]
                DG6=PL6[3]
                S6=PL6[4]
                CH_Req6=PL6[5]
                print(f"Received message at time {current_time}: lM6 {lam6}")
                print(f"Received message at time {current_time}: P6 {p6}")
                print(f"Received message at time {current_time}: DG6 {DG6}")
                print(f"Received message at time {current_time}: S6 {S6}")
                print(f"Received message at time {current_time}: CH_Req6 {CH_Req6}")
           
            def check_convergence(k):
                if k>=350:
                
                    return True
                else:
                    return False
                            
            converged=check_convergence(k)
            print("print the value of k",k)
            #Decide here for leadership role
            if current_time>20:
                if DG>DG6 or DG>DG4:
                    status=1
                    print(f"Leader selected at time {current_time}:LAM3")
                else:
                    print("Will be evaluated in post processing again")
            
                nei_status=[S4,S6]
                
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
                lam3_36.append(lam3)
            if current_time<=20:
                if k>=1 and (k-1)%5==0:
                    lam3=(1/2)*(lam7+lam3)+eps*Pdi3
                    lam3=round(lam3,5)
                    print("Value of lam3",lam3)
                    p3=(lam3-b)/(2*a)
                    if D<0 and p3>0:
                        p3=0
                    if D>0 and p3<0:
                        p3=0
                    if p3>f[9]:
                        p3=f[9]
                    Pdi3=(1/2)*(Pdi7+Pdi3)-(p3-p3o)
                    p3o=p3
                    print("power",p3)
                    temp=temp+1
                    PL=np.array([lam3,Pdi3,p3,DG,status,CH_Req])
            if current_time>20:
                if k==10:
                    print("Cluster head status",status)
                    print("Neighbor's status",S4,S6)
                if k>=1 and (k-1)%2==0:
                    # if current_time<60:
                            
                    # else:
                    if k>=10:
                        lam3=(1/2)*(lam5+lam3)+eps*Pdi3
                        lam3=round(lam3,5)
                    print("Value of lam3",lam3)
                    p3=(lam3-b)/(2*a)
                    if D<0 and p3>0:
                        p3=0
                    if D>0 and p3<0:
                        p3=0
                    if p3>f[9]:
                        p3=f[9]
                    
                    print("power",p3)
                    temp=temp+1                  
                    PL=np.array([lam3,Pdi3,p3,DG,status,CH_Req])
                        # h.helicsEndpointSendBytesTo(epid1, json.dumps(lam3), "Controller_Thermal2_ep2")
                if k>=3 and (k-3)%3==0:
                    if k>=10:
                        Pdi3=(1/2)*(Pdi6+Pdi3)-(p3+p4-p3o)
                        p3o=p3+p4


            else:
                print("Don't calculate")
            
            if not converged:
                h.helicsEndpointSendBytesTo(epid1, json.dumps(PL.tolist()), "Aggregator_DER_8500Node_ep5")
                h.helicsEndpointSendBytesTo(epid2, json.dumps(PL.tolist()), "Controller_Thermal4_ep1")
                h.helicsEndpointSendBytesTo(epid4, json.dumps(PL.tolist()), "Aggregator_DER_34Bus_ep6")
            else:
                print("Value of Power", p3)
                break
            
            k=k+1
        # print("Value of Power",(lam3-b)/(a*100))    
        #Ending of of iteration code
    if current_time>0 and current_time % 4 <= 1e-6: # it was 4 sec
        if lam3<0 and current_time>0:
            p3new=np.array([p3o,paux0_total])
        else:
            p3new=np.array([p3/100,paux0_total])
            
        h.helicsEndpointSendBytesTo(epid, json.dumps(p3new.tolist()), "TransmissionSim_ep7")
        print(f"sending {p3new}") 
status = h.helicsFederateDisconnect(fed)
h.helicsFederateDestroy(fed)        
# h.helicsFederateFinalize(fed)
# h.helicsFederateDisconnect(fed)

# h.helicsFederateFree(fed)
# h.helicsCloseLibrary()
print("Federate finalized")
lam3_df=pd.DataFrame(lam3_36,columns=['lam3'])
lam3_df.to_csv(dir_to_Controller+ "\\iteration_lam3"+".csv")



