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
filename = "Controller_Thermal5.json"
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
epid1= h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep1", "")#send or receive from 4
epid2= h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep2", "")#send or receive from 1
epid3= h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep3", "")
# epid2 = h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep2", "")# send or recive lamda
# filter1_id = h.helicsFederateRegisterFilter(fed, h.HELICS_FILTER_TYPE_CUSTOM, "filter1")
# h.helicsFilterAddDestinationTarget(filter1_id, "TransmissionSim_ep1")

#h.helicsFilterSet(filter1_id, "delay", 0.1)

# define pub and sub directly:

################### Now start executation ###################
h.helicsFederateEnterExecutingMode(fed)
print(f"{federate_name}: Entering execution mode", flush=True)
total_interval=int(60)
update_interval = 0.1
print("Value of update interval",update_interval)
current_time = 0
paux0_total=0
paux0_new5 = np.zeros(num_TurbineGov)
KI=0.18
lam5_36=[]
for request_time in np.arange(0, total_time, simulation_step_time):
    while current_time < request_time:
        current_time = h.helicsFederateRequestTime(fed, request_time)
    print(f"current_time={current_time}")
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
    # paux0_new5 = paux0_new5 - ACE * simulation_step_time * 0.18* KI
    # if current_time <= 5:
    #     paux0_new = paux0_new - ACE*simulation_step_time*0.18*KI
    # else:
    #     paux0_new = paux0_new - ACE * simulation_step_time * 0.225 * KI

    print(f"paux0_new5={paux0_new5}")
    
        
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
    paux0_total=paux0_total - ACE * simulation_step_time * 1*KI
    print("Value of paux0_total",paux0_total)
    if current_time>0 and current_time % 4 <= 1e-6:
        k=1
        D=paux0_total*100
        if current_time<=20:
            p5o=D/5
        else:
            p5o=3*D/5
        p5=0
        a=0.076
        b=2
        eps=0.029
        lam5=2*a*p5o+b
        temp=1
        Pdi5=0
        lam5=round(lam5,5)
        PL=np.array([lam5,Pdi5,p5])
        DG=1
        status=0
        CH_Req=0
        neigh=[6]
        PL=np.array([lam5,Pdi5,p5,DG,status,CH_Req])
        # h.helicsEndpointSendBytesTo(epid1, json.dumps(PL.tolist()), "Controller_Thermal4_ep2")
        h.helicsEndpointSendBytesTo(epid2, json.dumps(PL.tolist()), "Aggregator_DER_34Bus_ep5")
        h.helicsEndpointSendBytesTo(epid3, json.dumps(PL.tolist()), "Controller_Thermal3_ep3") 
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
                lam4=PL1[0]
                Pdi4=PL1[1]
                print(f"Received message at time {current_time}: lM4 {lam4}")
                print(f"Received message at time {current_time}: Pdi4 {Pdi4}")
            while h.helicsEndpointHasMessage(epid2):
                m = h.helicsEndpointGetMessage(epid2)
                message = json.loads(m.data)
                PL6=np.array(message)
                lam6=PL6[0]
                Pdi6=PL6[1]
                DG6=PL6[3]
                S6=PL6[4]
                print(f"Received message at time {current_time}: lM6 {lam6}")
                print(f"Received message at time {current_time}: Pdi6 {Pdi6}")
                print(f"Received message at time {current_time}: DG6 {DG6}")
                print(f"Received message at time {current_time}: S6 {S6}")
            
           
            def check_convergence(k):
                if k>=350:
                
                    return True
                else:
                    return False
                            
            converged=check_convergence(k)
            print("print the value of k",k)  
            if current_time==36:
                lam5_36.append(lam5)             
            if current_time<=20:
                if k>=3 and (k-3)%5==0:
                    lam5=(1/2)*(lam4+lam5)+eps*Pdi5
                    lam5=round(lam5,5)
                    print("Value of lam5",lam5)
                    p5=(lam5-b)/(2*a)
                    if D<0 and p5>0:
                        p5=0
                    if D>0 and p5<0:
                        p5=0
                    if p5>f[11]:
                        p5=f[11]
                    Pdi5=(1/2)*(Pdi4+Pdi5)-(p5-p5o)
                    p5o=p5
                    print("power",p5)
                    temp=temp+1
                    PL=np.array([lam5,Pdi5,p5,DG,status,CH_Req])
            
            #Decide here for leadership role
            if current_time>20:
                if DG>DG6:
                    status=1
                    print(f"Leader selected at time {current_time}:LAM5")
                else:
                    print("Will be evaluated in post processing again")
            
                nei_status=[S6]
               
                if all(element==0 for element in nei_status):
                    print("Round 2 needed \n")
                    if len(neigh)>1:
                        #Sends cluster head request
                        CH_Req=1
                elif all(element==1 and len(nei_status)>1 and status==0 for element in nei_status):
                    status=1
                else:
                    print("Algorithm is complete")
                
            if current_time>20:
                if k==10:
                    print("Cluster head status",status)
                    print("Neighbor's status",S6)            
                if k>=1 and (k-1)%3==0:
                    if k>=10:
                        lam5=(1/2)*(lam6+lam5)
                    lam5=round(lam5,5)
                    print("Value of lam5",lam5)
                    p5=(lam5-b)/(2*a)
                    if D<0 and p5>0:
                        p5=0
                    if D>0 and p5<0:
                        p5=0
                    if p5>f[8]:
                        p5=f[8]
                 
                    print("power",p5)
                    temp=temp+1
                    PL=np.array([lam5,Pdi5,p5,DG,status,CH_Req])
                    # h.helicsEndpointSendBytesTo(epid1, json.dumps(lam3), "Controller_Thermal2_ep2")
                # if k>=3 and (k-3)%3:
                    # Pdi5=(1/2)*(Pdi5+Pdi6)-(p5-p5o)
                    # p5o=p5

            else:
                print("Don't calculate")
            
            if not converged:
                h.helicsEndpointSendBytesTo(epid2, json.dumps(PL.tolist()), "Aggregator_DER_34Bus_ep5")
                print("sending to control3",PL)
                h.helicsEndpointSendBytesTo(epid3, json.dumps(PL.tolist()), "Controller_Thermal3_ep3")   
            else:
                print("Value of Power", p5)
                break
            
            k=k+1
    if current_time>0 and current_time % 4 <= 1e-6: # it was 4 sec
        if lam5<0 and current_time>0:
            p5new=np.array([p5o/100])
        else:
            p5new=np.array([p5/100])
            
        h.helicsEndpointSendBytesTo(epid, json.dumps(p5new.tolist()), "TransmissionSim_ep9")
        print(f"sending {p5new}")
            
status = h.helicsFederateDisconnect(fed)
h.helicsFederateDestroy(fed)
print('Federate finalized')
lam5_df=pd.DataFrame(lam5_36,columns=['lam5'])
lam5_df.to_csv(dir_to_Controller+ "\\iteration_lam5"+".csv")

