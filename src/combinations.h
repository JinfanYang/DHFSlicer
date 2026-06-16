#ifndef COMBINATIONS_H
#define COMBINATIONS_H

#include <vector>

class CombinationGenerator
{
public:
	CombinationGenerator(int n, int k);
	bool next(std::vector<int> &combination) const;

private:
	CombinationGenerator(const CombinationGenerator &o) = delete;
	CombinationGenerator(const CombinationGenerator &&o) = delete;
	void operator= (const CombinationGenerator &o) = delete;
	void operator= (const CombinationGenerator &&o) = delete;

private:
	int m_n;
	int m_k;
	mutable std::vector<int> m_next_combination;
	mutable bool m_still_valid;
	mutable std::string m_bitmask;
};


#endif COMBINATIONS_H