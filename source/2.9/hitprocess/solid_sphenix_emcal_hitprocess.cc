// G4 headers
#include "G4SystemOfUnits.hh"

// gemc headers
#include "solid_sphenix_emcal_hitprocess.h"

// Parameters read from solid_sphenix_emcal__parameters_<variation>.txt (geometry/ec_FA_sPHENIX_EMCal):
//   sphenix_emcal_birks_kB (mm/MeV; sPHENIX: 0.07943, Geant4 G4_POLYSTYRENE),
//   sphenix_emcal_time_min / sphenix_emcal_time_max (ns; sPHENIX cell timing window 0-60 ns).

double solid_sphenix_emcal_HitProcess :: par(const string& name)
{
	map<string, double>::const_iterator it = gpars.find(name);
	if(it == gpars.end()) {
		cout << " !!! solid_sphenix_emcal hit process: parameter " << name << " not found. Is the detector's __parameters file loaded? Exiting." << endl;
		exit(1);
	}
	return it->second;
}

// Birks quenching of one step (sPHENIX PHG4SpacalSteppingAction); neutral steps are not quenched.
static double birks(double edep, double dx, int charge, double kB)
{
	if (edep <= 0) return 0;
	if (charge == 0 || dx <= 0 || kB <= 0) return edep;
	return edep / (1. + kB * edep / dx);
}

map<string, double> solid_sphenix_emcal_HitProcess :: integrateDgt(MHit* aHit, int hitn)
{
	map<string, double> dgtz;
	vector<identifier> identity = aHit->GetId();

	const double kB   = par("sphenix_emcal_birks_kB");   // mm/MeV (gemc internal units: mm = MeV = 1)
	const double tmin = par("sphenix_emcal_time_min");   // ns (ns = 1)
	const double tmax = par("sphenix_emcal_time_max");

	vector<double> Edep   = aHit->GetEdep();   // MeV
	vector<double> dx     = aHit->GetDx();     // mm
	vector<int>    charge = aHit->GetCharges();
	vector<double> times  = aHit->GetTime();   // ns
	vector<G4ThreeVector> pos = aHit->GetPos(); // global, mm

	double edep = 0, edepB = 0, et = 0, ex = 0, ey = 0, ez = 0;
	for(unsigned s = 0; s < Edep.size(); s++) {
		if(times[s] < tmin || times[s] > tmax) continue;
		edep  += Edep[s];
		edepB += birks(Edep[s], dx[s], charge[s], kB);
		et    += Edep[s] * times[s];
		ex    += Edep[s] * pos[s].x();
		ey    += Edep[s] * pos[s].y();
		ez    += Edep[s] * pos[s].z();
	}

	dgtz["hitn"]   = hitn;
	dgtz["id"]     = 10000*identity[0].id + 10*identity[1].id + identity[2].id;
	dgtz["edep"]   = edep;
	dgtz["edepB"]  = edepB;
	dgtz["t"]      = edep > 0 ? et/edep : 0;
	dgtz["x"]      = edep > 0 ? ex/edep : 0;
	dgtz["y"]      = edep > 0 ? ey/edep : 0;
	dgtz["z"]      = edep > 0 ? ez/edep : 0;
	dgtz["nsteps"] = Edep.size();

	return dgtz;
}

// identity = (sector, block, fiber clad copy = 10000*tower + fiber id): keep the tower only,
// so that all fibers of one tower share one hit.
vector<identifier>  solid_sphenix_emcal_HitProcess :: processID(vector<identifier> id, G4Step* aStep, detector Detector)
{
	id[2].id = id[2].id / 10000;
	id[id.size()-1].id_sharing = 1;
	return id;
}

// - electronicNoise: returns a vector of hits generated / by electronics.
vector<MHit*> solid_sphenix_emcal_HitProcess :: electronicNoise()
{
	vector<MHit*> noiseHits;
	return noiseHits;
}

map< string, vector <int> >  solid_sphenix_emcal_HitProcess :: multiDgt(MHit* aHit, int hitn)
{
	map< string, vector <int> > MH;
	return MH;
}

// - charge: returns charge/time digitized information / step
map< int, vector <double> > solid_sphenix_emcal_HitProcess :: chargeTime(MHit* aHit, int hitn)
{
	map< int, vector <double> >  CT;
	return CT;
}

// - voltage: returns a voltage value for a given time.
double solid_sphenix_emcal_HitProcess :: voltage(double charge, double time, double forTime)
{
	return 0.0;
}
