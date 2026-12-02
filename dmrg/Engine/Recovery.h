/*
Copyright (c) 2009-2015, UT-Battelle, LLC
All rights reserved

[DMRG++, Version 5.]
[by G.A., Oak Ridge National Laboratory]

UT Battelle Open Source Software License 11242008

OPEN SOURCE LICENSE

Subject to the conditions of this License, each
contributor to this software hereby grants, free of
charge, to any person obtaining a copy of this software
and associated documentation files (the "Software"), a
perpetual, worldwide, non-exclusive, no-charge,
royalty-free, irrevocable copyright license to use, copy,
modify, merge, publish, distribute, and/or sublicense
copies of the Software.

1. Redistributions of Software must retain the above
copyright and license notices, this list of conditions,
and the following disclaimer.  Changes or modifications
to, or derivative works of, the Software should be noted
with comments and the contributor and organization's
name.

2. Neither the names of UT-Battelle, LLC or the
Department of Energy nor the names of the Software
contributors may be used to endorse or promote products
derived from this software without specific prior written
permission of UT-Battelle.

3. The software and the end-user documentation included
with the redistribution, with or without modification,
must include the following acknowledgment:

"This product includes software produced by UT-Battelle,
LLC under Contract No. DE-AC05-00OR22725  with the
Department of Energy."

*********************************************************
DISCLAIMER

THE SOFTWARE IS SUPPLIED BY THE COPYRIGHT HOLDERS AND
CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED
WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
COPYRIGHT OWNER, CONTRIBUTORS, UNITED STATES GOVERNMENT,
OR THE UNITED STATES DEPARTMENT OF ENERGY BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE
OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
DAMAGE.

NEITHER THE UNITED STATES GOVERNMENT, NOR THE UNITED
STATES DEPARTMENT OF ENERGY, NOR THE COPYRIGHT OWNER, NOR
ANY OF THEIR EMPLOYEES, REPRESENTS THAT THE USE OF ANY
INFORMATION, DATA, APPARATUS, PRODUCT, OR PROCESS
DISCLOSED WOULD NOT INFRINGE PRIVATELY OWNED RIGHTS.

*********************************************************

*/
/** \ingroup DMRG */
/*@{*/

/*! \file Recovery.h
 *
 *
 */

#ifndef DMRG_RECOVER_H
#define DMRG_RECOVER_H

#include "Checkpoint.h"
#include "OutputFileOrNot.h"
#include "ProgramGlobals.h"
#include <PsimagLite/Io/IoNg.h>
#include <PsimagLite/PredicateAwesome.h>
#include <PsimagLite/ProgressIndicator.h>
#include <PsimagLite/PsimagLite.h>
#include <PsimagLite/Vector.h>
#include <dirent.h>
#include <fstream>
#include <sys/stat.h>
#include <sys/types.h>

namespace Dmrg {

template <typename CheckpointType, typename TargetingType> class Recovery {

	using ParametersType     = typename CheckpointType::ParametersType;
	using RecoveryStaticType = Recovery<ParametersType, int>;
	using ComplexOrRealType  = typename CheckpointType::ComplexOrRealType;

	struct OptionSpec {

		OptionSpec()
		    : keepFiles(false)
		    , maxFiles(10)
		    , lessDisk(false)
		{ }

		bool     keepFiles;
		SizeType maxFiles;
		bool     lessDisk;
	};

	struct OpaqueRestart {

		OpaqueRestart()
		    : loopIndex(0)
		    , stepCurrent(0)
		{ }

		SizeType loopIndex;
		SizeType stepCurrent;
	};

public:

	using VectorStringType       = PsimagLite::Vector<PsimagLite::String>::Type;
	using BasisWithOperatorsType = typename CheckpointType::BasisWithOperatorsType;
	using WaveFunctionTransfType = typename CheckpointType::WaveFunctionTransfType;
	using IoType                 = typename CheckpointType::IoType;
	using VectorSizeType         = typename PsimagLite::Vector<SizeType>::Type;
	using DiskOrMemoryStackType  = typename CheckpointType::DiskOrMemoryStackType;
	using DiskStackType          = typename CheckpointType::DiskStackType;
	using VectorBlockType        = PsimagLite::Vector<VectorSizeType>::Type;
	using RealType               = typename CheckpointType::RealType;

	class SpecOptions {

	public:

		SpecOptions(bool& keepFiles, SizeType& maxFiles, bool& lessDisk)
		    : keepFiles_(keepFiles)
		    , maxFiles_(maxFiles)
		    , lessDisk_(lessDisk)
		{ }

		void operator()(PsimagLite::String str2)
		{
			if (str2.length() < 2 || str2[0] != '@')
				return;

			PsimagLite::String str = str2.substr(1, str2.length() - 1);

			if (str == "keep") {
				keepFiles_ = true;
				return;
			}

			if (str == "lessDisk") {
				lessDisk_ = true;
				return;
			}

			if (str.length() < 3)
				dieWithError(str);

			if (str[0] == 'M' && str[1] == '=') {
				PsimagLite::String each = str.substr(2, str.length() - 2);
				maxFiles_               = atoi(each.c_str());
				std::cerr << "Recovery Max files= " << maxFiles_ << "\n";
				return;
			}
		}

	private:

		bool&     keepFiles_;
		SizeType& maxFiles_;
		bool&     lessDisk_;
	};

	Recovery(const VectorBlockType&        siteIndices,
	         const CheckpointType&         checkpoint,
	         const WaveFunctionTransfType& wft,
	         const BasisWithOperatorsType& pS,
	         const BasisWithOperatorsType& pE)
	    : progress_("Recovery")
	    , predicateAwesome_(nullptr)
	    , siteIndices_(siteIndices)
	    , checkpoint_(checkpoint)
	    , wft_(wft)
	    , pS_(pS)
	    , pE_(pE)
	    , counter_(0)
	    , generation_(0)
	    , originOutput_(checkpoint.parameters().filename)
	    , originRestart_(checkpoint.parameters().options.isSet("restart")
	                         ? checkpoint.parameters().checkpoint.filename()
	                         : "")
	{
		procOptions();

		if (!checkpoint_.parameters().options.isSet("recoveryEnableRead"))
			return;

		if (!checkpoint_.parameters().autoRestart)
			return;

		readRecovery();

		VectorStringType parts;
		RecoveryStaticType::makeThreeParts(parts,
		                                   checkpoint_.parameters().checkpoint.filename());
		if (parts.size() == 3)
			counter_ = 1 + atoi(parts[1].c_str());
		if (counter_ >= optionSpec_.maxFiles)
			counter_ = 0;
	}

	~Recovery()
	{
		for (SizeType i = 0; i < optionSpec_.maxFiles; ++i) {
			PsimagLite::String prefix(RecoveryStaticType::recoveryFilePrefix());
			prefix += ttos(i);
			PsimagLite::String savedName(prefix + checkpoint_.parameters().filename);
			if (optionSpec_.keepFiles)
				continue;
			unlink(savedName.c_str());
		}

		delete predicateAwesome_;
		predicateAwesome_ = nullptr;
	}

	SizeType indexOfFirstFiniteLoop() const { return opaqueRestart_.loopIndex; }

	SizeType stepCurrent(ProgramGlobals::DirectionEnum direction) const
	{
		return (checkpoint_.parameters().autoRestart) ? opaqueRestart_.stepCurrent
		                                              : nonRecoveryStepCurrent(direction);
	}

	bool byLoop(RealType loopIndex, RealType time, RealType loopLength) const
	{
		return predicateAwesome_->isTrue("%l", loopIndex, "%t", time, "%ll", loopLength);
	}

	void write(const TargetingType& psi,
	           SizeType             loopIndex,
	           SizeType             stepCurrent,
	           int                  lastSign,
	           OutputFileOrNot&     ioOutCurrent,
	           PsimagLite::String   inputBlob) const
	{
		PsimagLite::String prefix(RecoveryStaticType::recoveryFilePrefix());
		prefix += ttos(counter_++);
		PsimagLite::String savedName(prefix + checkpoint_.parameters().filename);
		ioOutCurrent.flush();

		// copyFile(savedName.c_str(), ioOutCurrent.filename());

		typename IoType::Out ioOut(savedName, IoType::ACC_TRUNC);

		writeEnergies(ioOut, ioOutCurrent.filename());

		if (optionSpec_.lessDisk) {
			ioOut.createGroup("PARAMETERS");
			ioOut.write(checkpoint_.parameters().opOnSiteThreshold,
			            "PARAMETERS/opOnSiteThreshold");
		} else {
			PsimagLite::PsiBase64::Encode base64encode(inputBlob);
			ioOut.write(base64encode, "InputBase64Encoded");
			writeRecovery(ioOut, loopIndex, stepCurrent);
			checkpoint_.parameters().write("PARAMETERS", ioOut.serializer());
		}

		// taken from end of finiteDmrgLoops
		checkpoint_.write(pS_, pE_, ioOut);
		ioOut.createGroup("FinalPsi");
		psi.writeRecovery(siteIndices_[stepCurrent], ioOut, "FinalPsi");
		ioOut.write(lastSign, "LastLoopSign");
		ioOut.write(PsimagLite::IsComplexNumber<ComplexOrRealType>::True, "IsComplex");
		// wft dtor
		wft_.write(ioOut);

		ioOut.close();

		// checkpoint stacks
		checkpoint_.checkpointStacks(savedName);

		if (!optionSpec_.lessDisk) {
			typename IoType::Out ioOutComplete(savedName, IoType::ACC_RDW);
			ioOutComplete.write(SizeType(1), "Recovery/complete");
			ioOutComplete.close();
		}

		++generation_;

		if (counter_ >= optionSpec_.maxFiles)
			counter_ = 0;
	}

private:

	/* PSIDOC RecoverySave
	  This is a comma-separated list options; whitespace isn't allowed.
	  Supported options are as follows.

	  no, which disables RecoverySave, and is assumed if RecoverySave= is
	  absent from the input file. In other words, RecoverySave is disabled by default.

	  keep, which keeps recovery files even if the run finishes normally.
	  By default, all recovery files are deleted if the run finishes normally.

	  M=n, where n is the maximum number of recovery files that will be saved, before
	  the oldest file is overwritten. Defaults to 10.

	  lessDisk, which writes an explicit-restart-only checkpoint. Such a file can be
	  used later with RestartFilename, but cannot be selected automatically after a
	  crash and cannot be combined with recoveryEnableRead.

	  Any predicate awesome that can use the loop variable %l
	 */
	void procOptions()
	{
		PsimagLite::String str = checkpoint_.parameters().recoverySave;

		SpecOptions lambda(
		    optionSpec_.keepFiles, optionSpec_.maxFiles, optionSpec_.lessDisk);
		predicateAwesome_
		    = new PsimagLite::PredicateAwesome<SpecOptions>(str, ",", "&", &lambda);
	}

	static void dieWithError(PsimagLite::String str)
	{
		err("Syntax error for RecoverySave expression " + str + "\n");
	}

	static void copyFile(PsimagLite::String destName, PsimagLite::String sourceName)
	{
		std::ifstream source(sourceName.c_str(), std::ios::binary);
		std::ofstream dest(destName.c_str(), std::ios::binary);
		dest << source.rdbuf();
		source.close();
		dest.close();
	}

	void
	writeRecovery(typename IoType::Out& ioOut, SizeType loopIndex, SizeType stepCurrent) const
	{
		ioOut.createGroup("Recovery");

		ioOut.write(loopIndex, "Recovery/loopIndex");
		ioOut.write(stepCurrent, "Recovery/stepCurrent");
		ioOut.write(generation_, "Recovery/generation");
		ioOut.write(originOutput_, "Recovery/originOutput");
		ioOut.write(originRestart_, "Recovery/originRestart");
	}

	void readRecovery()
	{
		typename IoType::In ioIn2(checkpoint_.parameters().checkpoint.filename());

		ioIn2.read(opaqueRestart_.loopIndex, "Recovery/loopIndex");
		ioIn2.read(opaqueRestart_.stepCurrent, "Recovery/stepCurrent");
		try {
			ioIn2.read(generation_, "Recovery/generation");
			++generation_;
		} catch (...) {
			generation_ = 0;
		}

		try {
			ioIn2.read(originOutput_, "Recovery/originOutput");
			ioIn2.read(originRestart_, "Recovery/originRestart");
		} catch (...) {
			originOutput_  = checkpoint_.parameters().filename;
			originRestart_ = "";
		}
		ioIn2.close();
	}

	// set initial site to add to either system or environment:
	// this is a bit tricky and has been a source of endless bugs
	// basically we have pS on the left and pE on the right,
	// and we need to determine which site is to be added
	int nonRecoveryStepCurrent(ProgramGlobals::DirectionEnum direction) const
	{
		// all right, now we can get the actual site to add:
		SizeType       sitesPerBlock = checkpoint_.parameters().sitesPerBlock;
		VectorSizeType siteToAdd(sitesPerBlock);
		// left-most site of pE
		for (SizeType j = 0; j < sitesPerBlock; ++j)
			siteToAdd[j] = pE_.block()[j];

		if (direction == ProgramGlobals::DirectionEnum::EXPAND_ENVIRON) {
			// right-most site of pS
			for (SizeType j = 0; j < sitesPerBlock; ++j)
				siteToAdd[j] = pS_.block()[pS_.block().size() - 1 - j];
		}

		// now stepCurrent_ is such that sitesIndices_[stepCurrent_] = siteToAdd
		// so:
		int sc = PsimagLite::indexOrMinusOne(siteIndices_, siteToAdd);

		if (sc < 0)
			err("nonRecoveryStepCurrent(...): step current error\n");

		return sc; // phew!!, that's all folks, now bugs, go away!!
	}

	void writeEnergies(typename IoType::Out& ioOut, PsimagLite::String file) const
	{
		PsimagLite::String energyLabel
		    = checkpoint_.parameters().checkpoint.labelForEnergy();
		ioOut.flush();
		typename IoType::In ioIn(file);

		typename CheckpointType::VectorVectorRealType energies;
		CheckpointType::readEnergies(energies, energyLabel, ioIn);
		CheckpointType::writeEnergies(true, energyLabel, energies, ioOut);

		ioIn.close();
	}

	PsimagLite::ProgressIndicator              progress_;
	PsimagLite::PredicateAwesome<SpecOptions>* predicateAwesome_;
	OptionSpec                                 optionSpec_;
	OpaqueRestart                              opaqueRestart_;
	const VectorBlockType&                     siteIndices_;
	const CheckpointType&                      checkpoint_;
	const WaveFunctionTransfType&              wft_;
	const BasisWithOperatorsType&              pS_;
	const BasisWithOperatorsType&              pE_;
	mutable SizeType                           counter_;
	mutable SizeType                           generation_;
	mutable PsimagLite::String                 originOutput_;
	mutable PsimagLite::String                 originRestart_;
}; // class Recovery

template <typename ParametersType> class Recovery<ParametersType, int> {

public:

	static PsimagLite::String recoveryFilePrefix() { return "Recovery"; }

	static void checkOptions(PsimagLite::String                          recoverySave,
	                         const typename ParametersType::OptionsType& options)
	{
		if (recoverySave == "" || recoverySave == "no")
			return;

		if (!options.isSet("minimizeDisk"))
			return checkLessDisk(recoverySave, options);

		err("minimizeDisk cannot be used with RecoverySave\n");
	}

	// this function is called before the ctor
	static void autoRestart(ParametersType& params)
	{
		if (!params.options.isSet("recoveryEnableRead"))
			return;
		// params.filename must have been corrected already if necessary
		const bool               hasExplicitRestart = params.options.isSet("restart");
		const PsimagLite::String originRestart
		    = (hasExplicitRestart) ? params.checkpoint.filename() : "";
		RecoveryCandidate recovery
		    = getRecoveryFile(params.filename, hasExplicitRestart, originRestart);
		if (recovery.filename == "")
			return;

		// *  add the line RestartFilename= pointing to the data file of the
		// run to be restarted.
		params.checkpoint.setFilename(recovery.filename);
		// params.checkRestart(params.filename, recovery.filename, params.options,
		// "INTERNAL=");

		params.autoRestart          = true;
		params.autoRestartCompleted = (recovery.loopIndex >= params.finiteLoop.size());
	}

	static void makeThreeParts(std::vector<PsimagLite::String>& parts,
	                           PsimagLite::String               filename)
	{
		const PsimagLite::String prefix = recoveryFilePrefix();
		const SizeType           len    = prefix.length();
		if (filename.substr(0, len) != prefix)
			return;
		parts.push_back(prefix);

		PsimagLite::String buffer("");
		for (SizeType i = len; i < filename.length(); ++i) {
			if (isAdigit(filename[i])) {
				buffer += filename[i];
				continue;
			}
			break;
		}

		if (buffer == "")
			return;

		parts.push_back(buffer);

		SizeType lastPartLen = filename.length() - buffer.length() - len;
		parts.push_back(filename.substr(len + buffer.length(), lastPartLen));
	}

private:

	static void checkLessDisk(PsimagLite::String                          recoverySave,
	                          const typename ParametersType::OptionsType& options)
	{
		if (!options.isSet("recoveryEnableRead") || !hasLessDisk(recoverySave))
			return;

		err("RecoverySave @lessDisk cannot be used with recoveryEnableRead\n");
	}

	static bool hasLessDisk(PsimagLite::String recoverySave)
	{
		SizeType begin = 0;
		while (begin < recoverySave.length()) {
			SizeType end = recoverySave.find(',', begin);
			if (end == PsimagLite::String::npos)
				end = recoverySave.length();
			if (recoverySave.substr(begin, end - begin) == "@lessDisk")
				return true;
			begin = end + 1;
		}

		return false;
	}

	struct RecoveryCandidate {

		RecoveryCandidate()
		    : generation(0)
		    , loopIndex(0)
		    , generated(false)
		    , hasOrigin(false)
		    , mtime(0)
		{ }

		PsimagLite::String filename;
		SizeType           generation;
		SizeType           loopIndex;
		bool               generated;
		bool               hasOrigin;
		PsimagLite::String originOutput;
		PsimagLite::String originRestart;
		time_t             mtime;
	};

	static bool isAdigit(char c) { return (c > 47 && c < 58); }

	static void listFilesInDirectory(std::vector<PsimagLite::String>& files,
	                                 PsimagLite::String               path)
	{
		DIR*    dir = nullptr;
		dirent* ent = nullptr;
		if ((dir = opendir(path.c_str())) != nullptr) {
			while ((ent = readdir(dir)) != nullptr) {
				files.push_back(ent->d_name);
			}

			closedir(dir);
			return;
		}

		/* could not open directory */
		perror("");
	}

	static RecoveryCandidate getRecoveryFile(PsimagLite::String filename,
	                                         bool               hasExplicitRestart,
	                                         PsimagLite::String originRestart)
	{
		const PsimagLite::String        prefix = recoveryFilePrefix();
		std::vector<PsimagLite::String> files;
		listFilesInDirectory(files, ".");

		RecoveryCandidate generated;
		RecoveryCandidate legacy;

		for (SizeType i = 0; i < files.size(); ++i) {
			std::vector<PsimagLite::String> parts;
			makeThreeParts(parts, files[i]);
			if (parts.size() != 3 || parts[0] != prefix || parts[2] != filename)
				continue;

			RecoveryCandidate candidate;
			if (!probeRecoveryFile(candidate, files[i]))
				continue;
			if (hasExplicitRestart
			    && (!candidate.hasOrigin || candidate.originOutput != filename
			        || candidate.originRestart != originRestart))
				continue;

			if (candidate.generated) {
				if (generated.filename == ""
				    || candidate.generation > generated.generation
				    || (candidate.generation == generated.generation
				        && candidate.filename > generated.filename)) {
					generated = candidate;
				}
				continue;
			}

			if (legacy.filename == "" || candidate.mtime > legacy.mtime
			    || (candidate.mtime == legacy.mtime
			        && candidate.filename > legacy.filename)) {
				legacy = candidate;
			}
		}

		return (generated.filename == "") ? legacy : generated;
	}

	static bool probeRecoveryFile(RecoveryCandidate& candidate, PsimagLite::String file)
	{
		try {
			PsimagLite::IoNg::In ioIn(file);
			SizeType             stepCurrent = 0;
			ioIn.read(candidate.loopIndex, "Recovery/loopIndex");
			ioIn.read(stepCurrent, "Recovery/stepCurrent");

			try {
				ioIn.read(candidate.generation, "Recovery/generation");
			} catch (...) {
				struct stat fileStat;
				if (stat(file.c_str(), &fileStat) != 0) {
					ioIn.close();
					return false;
				}
				candidate.mtime = fileStat.st_mtime;
				ioIn.close();
				candidate.filename = file;
				return true;
			}

			SizeType complete = 0;
			try {
				ioIn.read(complete, "Recovery/complete");
			} catch (...) {
				ioIn.close();
				return false;
			}
			if (!complete) {
				ioIn.close();
				return false;
			}
			candidate.generated = true;
			try {
				ioIn.read(candidate.originOutput, "Recovery/originOutput");
				ioIn.read(candidate.originRestart, "Recovery/originRestart");
				candidate.hasOrigin = true;
			} catch (...) {
				candidate.hasOrigin = false;
			}

			ioIn.close();
			candidate.filename = file;
			return true;
		} catch (...) { }

		return false;
	}
};
} // namespace Dmrg
/*@}*/
#endif
