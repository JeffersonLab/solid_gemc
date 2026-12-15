#ifndef uRgroove_HITPROCESS_H
#define uRgroove_HITPROCESS_H 1

// gemc headers
#include "HitProcess.h"
#include "uRgroove_strip.h"


// Class definition

/// \class uRgroove_HitProcess
/// <b> FMT_HitProcess </b>\n\n
/// Compact XY/UV readout: shared primary ionization and gain per step,
/// nearest strip mapping, drift time and optional integrated charge threshold.
/// \author \n S. Procureur, G. Charles, M. Ungaro
/// \author mail: sebastien.procureur@cea.fr, gabriel.charles@cea.fr, ungaro@jlab.org\n\n\n

class uRgroove_HitProcess : public HitProcess
{
public:
	
	~uRgroove_HitProcess(){;}
	
	// - integrateDgt: returns digitized information integrated over the hit
	map<string, double> integrateDgt(MHit*, int);
	
	// - multiDgt: returns multiple digitized information / hit
	map< string, vector <int> > multiDgt(MHit*, int);
	
	// - charge: returns charge/time digitized information / step
	virtual map< int, vector <double> > chargeTime(MHit*, int);
	
	// - voltage: returns a voltage value for a given time. The input are charge value, time
	virtual double voltage(double, double, double);
	
	// The pure virtual method processID returns a (new) identifier
	// containing hit sharing information
	vector<identifier> processID(vector<identifier>, G4Step*, detector);
	
	// creates the HitProcess
	static HitProcess *createHitClass() {return new uRgroove_HitProcess;}
	
private:
	
	// constants initialized with initWithRunNumber
	static uRgrooveConstants uRgrooveC;
	
	void initWithRunNumber(int runno);
	
	// - electronicNoise: returns a vector of hits generated / by electronics.
	vector<MHit*> electronicNoise();
	
};

#endif
