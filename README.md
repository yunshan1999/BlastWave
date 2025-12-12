## Blastwave model + Local charge conservation (Only for Pion , used to try the dragon model with PID, cannot add LCC into this model sucessfully. Need much more tests.)

- Add signal : CMW signal and CME siganl
Switch spatial point correponding to shematic of CMW/CME. Tune the fCMW/fCME = 0 to choose the signal part. Note: adding signal needs 
to change setup of parameters.

calcTypBF can be set to false. It's QA for balance function, and slows down the running.
calcTypCME and calcTypCMW are options for later analyses, not the input of CME and CMW.
The event generation with LCC background ends around line 346.
If we only care about background removal, we can insert our ESS apporach after this line.
The input of CME/CMW signal is around line 447, and 628.

Each space point could emit one or two particles.
If it emits two particles, they bear opposite charges to mimic local charge conservation.

- Run the code : 
The code can be run directly with "root simpleBW.C" and switch "calcOnline=true" --> to calculate the final results/observables "online".
Also the code can be run on the PC farm with several sub-jobs. Turn calcOnline equals false, and store all of the TProfiles. The final
results can be obtained with the coresponding code "CalcOffline.C". 

When I add headers, the code compiles.
But it won't run, giving the error of 
terminate called after throwing an instance of 'std::bad_alloc'
  what():  std::bad_alloc

- To submit jobs on PC farm ... 
