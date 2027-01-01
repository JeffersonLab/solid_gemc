// G4 headers
#include "G4SystemOfUnits.hh"

// gemc headers
#include "solid_star_fecal_hitprocess.h"

// Parameters read from solid_star_fecal__parameters_<variation>.txt (geometry/ec_LA_STAR_FECal):
//   star_fecal_birks_kB (mm/MeV; 0.126 for polystyrene, Geant3 BIRK2 = 0.013 g/cm2/MeV as in STAR's WcalGeo1),
//   star_fecal_time_min / star_fecal_time_max (ns; per-step time window).

double solid_star_fecal_HitProcess :: par(const string& name)
{
	map<string, double>::const_iterator it = gpars.find(name);
	if(it == gpars.end()) {
		cout << " !!! solid_star_fecal hit process: parameter " << name << " not found. Is the detector's __parameters file loaded? Exiting." << endl;
		exit(1);
	}
	return it->second;
}

// Birks quenching of one step; neutral steps are not quenched.
static double birks(double edep, double dx, int charge, double kB)
{
	if (edep <= 0) return 0;
	if (charge == 0 || dx <= 0 || kB <= 0) return edep;
	return edep / (1. + kB * edep / dx);
}

map<string, double> solid_star_fecal_HitProcess :: integrateDgt(MHit* aHit, int hitn)
{
	map<string, double> dgtz;
	vector<identifier> identity = aHit->GetId();

	const double kB   = par("star_fecal_birks_kB");   // mm/MeV (gemc internal units: mm = MeV = 1)
	const double tmin = par("star_fecal_time_min");   // ns (ns = 1)
	const double tmax = par("star_fecal_time_max");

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
	dgtz["id"]     = identity[0].id;
	dgtz["edep"]   = edep;
	dgtz["edepB"]  = edepB;
	dgtz["t"]      = edep > 0 ? et/edep : 0;
	dgtz["x"]      = edep > 0 ? ex/edep : 0;
	dgtz["y"]      = edep > 0 ? ey/edep : 0;
	dgtz["z"]      = edep > 0 ? ez/edep : 0;
	dgtz["nsteps"] = Edep.size();

	return dgtz;
}

// One identifier (the tower id, set in the geometry); all steps of one tower share one hit.
vector<identifier>  solid_star_fecal_HitProcess :: processID(vector<identifier> id, G4Step* aStep, detector Detector)
{
	id[id.size()-1].id_sharing = 1;
	return id;
}

// - electronicNoise: returns a vector of hits generated / by electronics.
vector<MHit*> solid_star_fecal_HitProcess :: electronicNoise()
{
	vector<MHit*> noiseHits;
	return noiseHits;
}

map< string, vector <int> >  solid_star_fecal_HitProcess :: multiDgt(MHit* aHit, int hitn)
{
	map< string, vector <int> > MH;
	return MH;
}

// - charge: returns charge/time digitized information / step
map< int, vector <double> > solid_star_fecal_HitProcess :: chargeTime(MHit* aHit, int hitn)
{
	map< int, vector <double> >  CT;
	return CT;
}

// - voltage: returns a voltage value for a given time.
double solid_star_fecal_HitProcess :: voltage(double charge, double time, double forTime)
{
	return 0.0;
}
