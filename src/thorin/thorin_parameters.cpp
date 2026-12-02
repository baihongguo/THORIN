////////////////////////////////////////////////////////////////////////////////
// Copyright (C) 2018 Olivier Delaneau, University of Lausanne
// 
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
// 
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
// 
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
////////////////////////////////////////////////////////////////////////////////

#include <thorin/thorin_header.h>

void thorin::declare_options() {
	bpo::options_description opt_base ("Basic options");
	opt_base.add_options()
			("help", "Produce help message")
			("seed", bpo::value<int>()->default_value(15052011), "Seed of the random number generator")
			("thread,T", bpo::value<int>()->default_value(1), "Number of thread used")
			("scaffold-cM", bpo::value<float>()->default_value(3.0), "Minimal size for an IBD segment to be considered by the scaffold")
			("smooth", bpo::value<float>()->default_value(0.25), "Smooth IBD segments shorter than this threshold (cM)");

	bpo::options_description opt_input ("Input files");
	opt_input.add_options()
			("input,I", bpo::value< string >(), "Genotypes to be phased in VCF/BCF format")
			("region,R", bpo::value< string >(), "Target region");
	
	bpo::options_description opt_group ("Group related files");
	opt_input.add_options()
			("group,G", bpo::value< string >(), "Group assignement for target samples")
			("hole,H", bpo::value< string >(), "Common group for all target samples");

	bpo::options_description opt_hmm ("HMM parameters");
	opt_hmm.add_options()
			("map,M", bpo::value< string >(), "Genetic map")
			("effective-size", bpo::value<int>()->default_value(15000), "Effective size of the population");

	bpo::options_description opt_output ("Output files");
	opt_output.add_options()
			("output,O", bpo::value< string >(), "HMM sumation per group")
			("ibd", bpo::value< string >(), "Output IBD segments")
			("ibd-groups", bpo::value< string >(), "Output haplotype-specific IBD segments for each group separately (any number of groups)")
			("scaffold", bpo::value< string >(), "Produces a IBD-based haplotype scaffold for inter-chromosomal phasing")
			("log", bpo::value< string >(), "Log file");

	descriptions.add(opt_base).add(opt_input).add(opt_group).add(opt_hmm).add(opt_output);
}

void thorin::parse_command_line(vector < string > & args) {
	try {
		bpo::store(bpo::command_line_parser(args).options(descriptions).run(), options);
		bpo::notify(options);
	} catch ( const boost::program_options::error& e ) { cerr << "Error parsing command line arguments: " << string(e.what()) << endl; exit(0); }

	if (options.count("help")) { cout << descriptions << endl; exit(0); }

	if (options.count("log") && !vrb.open_log(options["log"].as < string > ()))
		vrb.error("Impossible to create log file [" + options["log"].as < string > () +"]");

	vrb.title("THORIN - Target Haplotype ORigin INference");
	vrb.bullet("Author        : Olivier DELANEAU & Robin HOFMEISTER & Théo CAVINATO, University of Lausanne");
	vrb.bullet("Contact       : olivier.delaneau@gmail.com, robin.j.hofmeister@gmail.com, theo.cavinato@gmail.com");
	vrb.bullet("Version       : 1.3.1 (fork: per-group IBD output)");
	vrb.bullet("Run date      : " + tac.date());
}

void thorin::check_options() {
	if (!options.count("input"))
		vrb.error("You must specify one input file using --input");

	if (!options.count("region"))
		vrb.error("You must specify a region or chromosome to phase using --region");

	if (!options.count("map"))
		vrb.error("You must specify a genetic map file using --map");

	if (!options.count("output") && !options.count("ibd") && !options.count("ibd-groups") && !options.count("scaffold"))
		vrb.error("You must specify at least one output: --output, --ibd, --ibd-groups or --scaffold");

	if (!options.count("group"))
		vrb.error("You must specify one input group file using --group");

	if (options.count("seed") && options["seed"].as < int > () < 0)
		vrb.error("Random number generator needs a positive seed value");

	if (options.count("thread") && options["thread"].as < int > () < 1)
		vrb.error("You must use at least 1 thread");

	if (!options["thread"].defaulted() && !options["seed"].defaulted())
		vrb.warning("Using multi-threading prevents reproducing a run by specifying --seed");

	if (!options["effective-size"].defaulted() && options["effective-size"].as < int > () < 1)
		vrb.error("You must specify a positive effective size");

	if (options.count("smooth") && options["smooth"].as < float > () < 0.0)
		vrb.error("Smoothing threshold must be non-negative (>= 0.0 cM)");
}

void thorin::verbose_files() {
	vrb.title("Files:");
	vrb.bullet("Input VCF     : [" + options["input"].as < string > () + "]");
	if (options.count("hole")) vrb.bullet("Hole VCF      : [" + options["hole"].as < string > () + "]");
	vrb.bullet("Grouping      : [" + options["group"].as < string > () + "]");
	vrb.bullet("Genetic Map   : [" + options["map"].as < string > () + "]");
	if (options.count("output")) vrb.bullet("Output        : [" + options["output"].as < string > () + "]");
	if (options.count("ibd")) vrb.bullet("Output IBD    : [" + options["ibd"].as < string > () + "]");
	if (options.count("ibd-groups")) vrb.bullet("IBD by group  : [" + options["ibd-groups"].as < string > () + "]");
	if (options.count("scaffold")) vrb.bullet("Scaffold      : [" + options["scaffold"].as < string > () + "]");
	if (options.count("log")) vrb.bullet("Output LOG    : [" + options["log"].as < string > () + "]");
}

void thorin::verbose_options() {
	vrb.title("Parameters:");
	vrb.bullet("Seed    : " + stb.str(options["seed"].as < int > ()));
	vrb.bullet("Threads : " + stb.str(options["thread"].as < int > ()) + " threads");
	vrb.bullet("HMM     : Recombination rates given by genetic map");
	if (!options["smooth"].defaulted() && options["smooth"].as < float > () > 0.0)
		vrb.bullet("Smoothing : " + stb.str(options["smooth"].as < float > (), 2) + " cM");
}
