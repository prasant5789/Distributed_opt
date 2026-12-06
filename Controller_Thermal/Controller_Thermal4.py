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
filename = "Controller_Thermal4.json"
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
epid1= h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep1", "")#send or receive from 3
epid2= h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep2", "")#send or receive from 5
epid3= h.helicsFederateRegisterGlobalEndpoint(fed, federate_name+"_ep3", "")#send or receive from 5
# filter1_id = h.helicsFederateRegisterFilter(fed, h.HELICS_FILTER_TYPE_CUSTOM, "filter1")
# h.helicsFilterAddDestinationTarget(filter1_id, "TransmissionSim_ep1")

#h.helicsFilterSet(filter1_id, "delay", 0.1)

# define pub and sub directly:

h.helicsFederateEnterExecutingMode(fed)
print(f"{federate_name}: Entering execution mode", flush=True)
total_interval=int(60)
update_interval = 0.1
print("Value of update interval",update_interval)
################### Now start executation ###################
current_time = 0
paux0_total=0
paux0_new4 = np.zeros(num_TurbineGov)
KI=0.18
lam4_36=[]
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
    # paux0_new4 = paux0_new4 - ACE * simulation_step_time * 0.18* KI
    # print("print total power",paux0_new4)

    # if current_time <= 5:
    #     paux0_new = paux0_new - ACE*simulation_step_time*0.18*KI
    # else:
    #     paux0_new = paux0_new - ACE * simulation_step_time * 0.225 * KI

    print(f"paux0_new4={paux0_new4}")
    if current_time % 4 <= 1e-6: # it was 4 sec
        h.helicsEndpointSendBytesTo(epid, json.dumps(paux0_new4.tolist()), "TransmissionSim_ep8")
        print(f"sending {paux0_new4}")
        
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
    paux0_total=paux0_total - ACE * simulation_step_time * 1 * KI
    print("Value of paux0_total",paux0_total)
   
    if current_time>0 and current_time % 4 <= 1e-6:
        k=1
        D=paux0_total*100
        if current_time<=20:
            p4o=D/5
        else:
            p4o=2*D/5
        p4=0
        a=0.091
        b=4
        eps=0.029
        lam4=2*a*p4o+b
        temp=1
        Pdi4=0
        lam4=round(lam4,5)
        PL=np.array([lam4,Pdi4,p4])
        DG=1
        status=0
        CH_Req=0
        neigh=[3]
        PL=np.array([lam4,Pdi4,p4,DG,status,CH_Req])
        h.helicsEndpointSendBytesTo(epid1, json.dumps(PL.tolist()), "Controller_Thermal3_ep2")
        # h.helicsEndpointSendBytesTo(epid2, json.dumps(PL.tolist()), "Controller_Thermal5_ep1")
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
                PL3=np.array(message)
                lam3=PL3[0]
                Pdi3=PL3[1]  
                p3=PL3[2]
                DG3=PL3[3]
                S3=PL3[4]
                print(f"Received message at time {current_time}: lM3 {lam3}")
                print(f"Received message at time {current_time}: Pdi3 {Pdi3}")
                print(f"Received message at time {current_time}: DG3 {DG3}")
                print(f"Received message at time {current_time}: S3 {S3}")
                
            # while h.helicsEndpointHasMessage(epid2):
                # m = h.helicsEndpointGetMessage(epid2)
                # message = json.loads(m.data)
                # PL2=np.array(message)
                # lam5=PL2[0]
                # Pdi5=PL2[1]
                # print(f"Received message at time {current_time}: lM5 {lam5}")
                # print(f"Received message at time {current_time}: Pdi5 {Pdi5}")
            
           
            def check_convergence(k):
                if k>=350:
                
                    return True
                else:
                    return False
                            
            converged=check_convergence(k)
            print("print the value of k",k)  
            if current_time==36:
                lam4_36.append(lam4) 
            if current_time<=20:
                if k>=2 and (k-2)%5==0:                    
                    lam4=(1/2)*(lam4+lam3)+eps*Pdi4
                    lam4=round(lam4,5)
                    print("Value of lam4",lam4)
                    p4=(lam4-b)/(2*a)
                    if D<0 and p4>0:
                        p4=0
                    if D>0 and p4<0:
                        p4=0
                    if p4>f[10]:
                        p4=f[10]
                    Pdi4=(1/2)*(Pdi4+Pdi3)-(p4-p4o)
                    p4o=p4
                    print("power",p4)
                    temp=temp+1
                    PL=np.array([lam4,Pdi4,p4,DG,status,CH_Req])
            
            #Decide here for leadership role
            if current_time>20:
                if DG>DG3:
                    status=1
                    print(f"Leader selected at time {current_time}:LAM4")
                else:
                    print("Will be evaluated in post processing again")
            #Checking the status of neighbor
                nei_status=[S3]            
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

   
            if current_time>20:
                if k==10:
                    print("Cluster head status",status)
                    print("Neighbor's status",S3)
                if k>=2 and (k-2)%2==0:
                    if k>=10:
                        lam4=(1/2)*(lam3+lam4)
                    lam4=round(lam4,5)
                    print("Value of lam4",lam4)
                    p4=(lam4-b)/(2*a)
                    if D<0 and p4>0:
                        p4=0
                    if D>0 and p4<0:
                        p4=0
                    if p4>f[10]:
                        p4=f[10]
                   
                    print("power",p4)
                    temp=temp+1
                    PL=np.array([lam4,Pdi4,p4,DG,status,CH_Req])
                

            else:
                print("Don't calculate")
            
            if not converged:
                h.helicsEndpointSendBytesTo(epid1, json.dumps(PL.tolist()), "Controller_Thermal3_ep2")
                h.helicsEndpointSendBytesTo(epid2, json.dumps(PL.tolist()), "Controller_Thermal5_ep1")
                h.helicsEndpointSendBytesTo(epid3, json.dumps(PL.tolist()), "Aggregator_DER_8500Node_ep6")
                
            else:
                print("Value of Power", p4)
                break
            
            k=k+1
    
    if current_time>0 and current_time % 4 <= 1e-6: # it was 4 sec
        if lam4<0 and current_time>0:
            p4new=np.array([p4o/100])
        else:
            p4new=np.array([p4/100])
            
        h.helicsEndpointSendBytesTo(epid, json.dumps(p4new.tolist()), "TransmissionSim_ep8")
        print(f"sending {p4new}")
          
status = h.helicsFederateDisconnect(fed)
h.helicsFederateDestroy(fed)
print('Federate finalized')
lam4_df=pd.DataFrame(lam4_36,columns=['lam4'])
lam4_df.to_csv(dir_to_Controller+ "\\iteration_lam4"+".csv")

