#include "combinations.h"
#include <algorithm>
#include <numeric>
#include <unordered_set>


CombinationGenerator::CombinationGenerator(int n, int k)
	: m_n(n)
	, m_k(k)
	, m_still_valid(true)
{
	m_bitmask.resize(m_k, 1); // K leading 1's
	m_bitmask.resize(m_n, 0); // N-K trailing 0's

	for (int i = 0; i < m_n; ++i)
		if (m_bitmask[i])
			m_next_combination.push_back(i);
}

bool CombinationGenerator::next(std::vector<int> &combination) const
{
	combination.clear();

	if (m_next_combination.size() == 0)
		return false;

	combination = m_next_combination;

	m_next_combination.clear();
	m_still_valid = std::prev_permutation(m_bitmask.begin(), m_bitmask.end());
	if (m_still_valid)
		for (int i = 0; i < m_n; ++i)
			if (m_bitmask[i])
				m_next_combination.push_back(i);

	return true;
}