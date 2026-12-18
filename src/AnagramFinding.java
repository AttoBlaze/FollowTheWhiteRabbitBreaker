import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.StringJoiner;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Executor;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.function.Predicate;

public class AnagramFinding {

    public static HashSet<String> FindAnagrams(int[] wordLengths, Predicate<Integer> countConstriction, String[][] words, long[][] factorizations, long anagramFactorization, ArrayList<Future<PermutationResults>> results) {
        //find out possible word length combinations
		ArrayList<int[]> wordCounts = CoinChange(Main.anagramString.replaceAll("\\s+","").length(),wordLengths,countConstriction);

		//get all anagrams impartial to word order
        GetAllAnagrams(wordCounts,wordLengths, results, words, factorizations, anagramFactorization);
		return GetAllFoundAnagrams(results);
    }

    /* Coin change algorithm:
	 * |	The idea is that for any given list of coins and a sum (using only positive integers), how many unique ways can 
	 * |	you add together coins to get the sum?
	 * |	fx. for coins = [3,2,1] and sum = 5:
	 * |		5 = 3+2
	 * |		5 = 3+1+1
	 * |		5 = 2+2+1
	 * |		5 = 2+1+1+1
	 * |		5 = 1+1+1+1+1
	 * |	eg. anwser = 5.
	 * 	
	 * This is an original dynamic solution to the problem which i implemented in a different project.
	 * Here, it is used to find all the different ways you can add together words of given lengths to get a final
	 * sentence which contains n letters.
	 * So fx. for the previous example, think "how many different ways can you make a sentence consisting of 5 letters, using 
	 * only 3, 2, and 1 letter words?".
	 * Specifically, think of how many of each word length you would need to get the desired result instead of thinking about the actual words themselves 
	 * (eg. one 3 letter word and one 2 letter word can together make a 5 letter sentence (result here would be [1,1,0])).
	 * We additionally apply a constriction here to the total number of words used (Fx the final sentence must consist of 3 words (eg. x -> x==3))
	 * In the end this means that we can use this algorithm to get a list of how many words of each length we we will need to make a final sentence which
	 *  1: consist of an appropriate number of words
	 *  2: contain the same amout of letters as our message anagram.
	 * This effectively means that we can skip any process related to checking the length of words and can jump straight to creating sentences and finding anagrams.
	 * 
	 * Final note: 
	 * The comments in this method are copied over and as such are contextual to coin change. Remember that the ideas discussed still apply, even though the 
	 * subject of this method's comments is that of coins.
	 * 
	 * New final note:
	 * Just to correct myself, this isnt actually exactly coinchange. Its related, sure, but in the normal coin change, its only about the amount of variations, not the variations themselves.
	 * But ill keep calling it coin change anyway because i cant be bothered.
	 */
	private static ArrayList<int[]> CoinChange(int amount,int[] coins, Predicate<Integer> countConstriction) {
		//initialize stuff
        int currentCoinIndex = 0,
            currentCoinTotal = 0;
        int[] amountOfCoins = new int[coins.length];
        var variations = new ArrayList<int[]>(); 
        
        while(true) {
            //if we have added all the coins we can then check for a complete sum
            if (currentCoinIndex>=coins.length) {
                //if we have the correct total then we have completed a variation
                if (currentCoinTotal==amount) {
                	//get the total amount of coins used in this variation
                	int coinCount = 0; for (int i:amountOfCoins) coinCount+=i;
                	
                	//check if count constrictions apply, and if so, add the the list of variationss
                	if (countConstriction.test(coinCount)) {
                		variations.add(amountOfCoins.clone());
                	}
                }

                //go backwards to find the smallest coin we can remove to create a new variation
                do if (currentCoinIndex<=0) {//if the smallest coin we can remove is bigger than the biggest coin, then we have checked all variations. 
            		//return matches
            		return variations;  
                }
                while (amountOfCoins[--currentCoinIndex]==0);

                //remove one of said coins
                amountOfCoins[currentCoinIndex]--;
                currentCoinTotal-=coins[currentCoinIndex];
            }
            else {
            	//increase coin count
                int coinAmount = (int)(amount-currentCoinTotal)/coins[currentCoinIndex];
                amountOfCoins[currentCoinIndex] = coinAmount;
                currentCoinTotal+= coins[currentCoinIndex]*coinAmount;
            }
            
            //find the next coin we can add as the biggest coin smaller than the last removed coin
            do if (++currentCoinIndex>=coins.length) break;
            while (amount-currentCoinTotal<coins[currentCoinIndex]);
        }
    }

	//gets all unique anagrams impartial of word order (aka. all unique combinations of words which result in an anagram)
	private static void GetAllAnagrams(ArrayList<int[]> wordCounts, int[] wordLengths, ArrayList<Future<PermutationResults>> results, String[][] words, long[][] factorizations, long anagramFactorization) {
		var executor = Executors.newFixedThreadPool(Main.threads);

		//create status writer (writes running test results)
        var statusWriter = new Runnable() {
        	public void run() {
        		int i=0;
        		long time = System.currentTimeMillis();
    			while (results.isEmpty() || !executor.isTerminated()) {	
        			//print status
        			TrustPilotMD5.PrintTests(GetFinishedResultsAmount(results),wordCounts.size());
        			
        			//sleep thread
    				try {Thread.sleep((++i)*Main.statusInterval-(System.currentTimeMillis()-time));} 
    				catch (InterruptedException e) {}
        		}
        	}
        };
		
		//start the status writer
		new Thread(statusWriter).start();
		
		for (int i=0;i<Main.threads;i++) {
			for (int j=0;j<wordCounts.size();j++) {
				results.add(executor.submit(CandidateFinderDelegator(factorizations, words, wordCounts.get(j), wordLengths, anagramFactorization, i)));
			}
		}
        
        //await threads termination
		executor.shutdown();
		try {
			executor.awaitTermination(99999, TimeUnit.SECONDS);
		} catch (Exception e) {}
	}

	public static int GetFinishedResultsAmount(ArrayList<Future<PermutationResults>> results) {
		int result = 0;
		try {
			for (var r : results) {
				if (r.isDone()) result += r.get().matches.size();
			}
		} catch (Exception e) {}
		return result;
	}

	public static HashSet<String> GetAllFoundAnagrams(ArrayList<Future<PermutationResults>> results) {
		var result = new HashSet<String>();
		try {
			for (var r : results) {
				if (r.isDone()) result.addAll(r.get().matches);
			}
		} catch (Exception e) {}
		return result;	
	}

	private static Callable<PermutationResults> CandidateFinderDelegator(long[][] Factorizations, String[][] Words, int[] countCombination, int[] WordLengths, long target, int thread) {
		Callable<PermutationResults> worker = () -> {
			var batch = new ArrayList<String>();
			var tests = CandidatePermutations(batch, Factorizations, Words, countCombination, WordLengths, target, thread);
			return new PermutationResults(tests,new HashSet<String>(batch));
		};
		return worker;
	}

	private static long CandidatePermutations(ArrayList<String> matches, long[][] Factorizations, String[][] Words, int[] countCombination, int[] WordLengths, long target, int thread) {
		//get total amount of words
		int wordAmount = 0;
		for (var count : countCombination) wordAmount += count;

		//make arrays only containing info for the needed words
		var factorizations = new long[wordAmount][];
		var words = new String[wordAmount][];
		var wordLengths = new int[wordAmount];
		var wordCounts = new int[wordAmount];
		var prevIsSameCount = new boolean[wordAmount];
		for(int i=0, index = 0 ; i<countCombination.length ; i++) {
			for (int j=0; j<countCombination[i]; j++) {
				factorizations[index] = Factorizations[WordLengths[i]];
				words[index] = Words[WordLengths[i]];
				wordLengths[index] = WordLengths[i];
				wordCounts[index] = Words[WordLengths[i]].length;
				index++;
			}
		}
		//System.out.println(wordLengths[0]);
		for(int i=1; i<wordAmount; i++) {
			prevIsSameCount[i] = wordLengths[i] == wordLengths[i-1];
		//	System.out.println(wordLengths[i]);
		//	System.out.println(prevIsSameCount[i]);
		}
		
		return CheckPermutationBranches(wordCounts, wordLengths, factorizations, words, prevIsSameCount, matches, target, thread);
	}
	
	private static long FindCandidatePermutations(long candidate, long target, long[][] factorizations, boolean[] prevIsSameCount, int[] workingIndexes, int index, int maxIndex, ArrayList<int[]> list) {
		//no reason to check factors we know will result in too big of a factorization
		int maxPoint = Arrays.binarySearch(factorizations[index],target/candidate);

		//if its the final layer of factorizations; each factorization is unique, so we can just binary search for the factor we are looking for.
		if(index == workingIndexes.length-1) {
			if (maxPoint>=0) {
				workingIndexes[index] = maxPoint;
				list.add(workingIndexes.clone());
			}
			return 0;
		}
		int max = Math.min(-maxPoint-1,maxIndex);
		long testsMade = max;
		
		//we check if the anagram factorization will not be possible using the current factor by checking if the target factorization is still divisible to it.
		for(int i=0; i<max; i++) {
			long test = candidate * factorizations[index][i];
			if(target % test == 0) {
				workingIndexes[index] = i;

				//not the final layer of factorizations; that can be done using binary search.
				if(index!=workingIndexes.length-1) {
					testsMade += FindCandidatePermutations(
						test, 
						target, 
						factorizations, 
						prevIsSameCount, 
						workingIndexes, 
						index+1, 
						prevIsSameCount[index+1]? i:factorizations[index+1].length,
						list
					);
				}
			}
		}
		return testsMade;
    }

	private static long CheckPermutationBranches(int[] wordCounts, int[] wordLength, long[][] factorizations, String[][] words, boolean[] prevIsSameCount, ArrayList<String> matches, long target, int thread) {
		//get candidates
		var candidates = new ArrayList<int[]>();
		long testsMade = 0;
		int[] workingIndexes = new int[wordCounts.length];
		for(int i=thread; i<wordCounts[0]; i+= Main.threads) {
			workingIndexes[0] = i;
			testsMade += FindCandidatePermutations(factorizations[0][i], target, factorizations, prevIsSameCount, workingIndexes, 1, factorizations[1].length, candidates);
		}

		//build anagrams and add to list
		StringBuilder builder = new StringBuilder();
		for(var c : candidates) {
			var temp = BuildWords(c,wordLength,words,builder," ");
			matches.add(temp);
		}
		
		return testsMade;
	}

	private static String BuildWords(int[] indexes, int[] wordLength, String[][] words, StringBuilder builder, String seperator) {
		//create word
		for (int i=0;i<indexes.length;i++) {
			builder.append(words[i][indexes[i]]);
			builder.append(" ");
		}
		String result = builder.toString().substring(0,builder.toString().length()-seperator.length());
		builder.setLength(0);
		return result;
	}
	
	/*
	//checks a single variation from coinchange 
	private static long CheckPermutation(int[] WordLengthCounts, int[] WordLengths, HashSet<String> matches, long[][] factorizations, String[][] words, long anagramFactorization) {
		//initialize ALOT of stuff.
		long testsMade = 0;																//tracks the amount of combinations checked
		int wordSizesCount = 0; for (int i:WordLengthCounts) if (i>0) wordSizesCount++;	//word arrays only containing relevant word lengths
		int[] wordLengthCounts = new int[wordSizesCount],
			  wordLengths = new int[wordSizesCount];
		int index = 0; for(int i=0;i<WordLengthCounts.length;i++) {
			if (WordLengthCounts[i]>0) {
				wordLengthCounts[index] = WordLengthCounts[i];
				wordLengths[index] = WordLengths[i];
				index++;
			}
		}
		int[][] indexes = new int[wordSizesCount][];									//tracks indexes in the word arrays
		for(int i=0;i<indexes.length;i++) indexes[i] = new int[wordLengthCounts[i]];
		StringBuilder builder = new StringBuilder();									//to get words (StringBuilder is faster than String +=)
		
		do {
			//get words factorization
			long result = 1;
			for (int i=0;i<wordLengthCounts.length;i++) {
				for(int j=0;j<wordLengthCounts[i];j++) {
					result *= factorizations[wordLengths[i]][indexes[i][j]];
				}
			}
			
			//check if word is an anagram by doing prime factorization
			testsMade++;
			if (result==anagramFactorization) {
				
				//build anagram and add to list
				matches.add(BuildWords(wordLengthCounts,indexes,wordLengths,words,builder," "));
			}
		} 
		//increment indexes
		while (IncrementWordIndexes(wordLengthCounts,indexes,wordLengths,words));
		return testsMade;
	}
	
	//increment indexes. To prevent the list being partial to order, indexes for the same-length words are stored in an array, where when one of these indexes overflow from the word length counts, the index is set to the left index (after incrementing)
	//this creates a list of words impartial to order, as no non unique word combinations are made. This saves significant computation, especially with more same-length words.
	//Basically, for two indexes where the word length count is 3:
	//	[0,0] --> [0,1] --> [0,2] -->
	//	[1,1] --> [1,2] -->
	//	[2,2]
	//Notice that all of these combinations are unique.
	private static boolean IncrementWordIndexes(int[] wordLengthCounts, int[][] indexes, int[] wordLengths, String[][] wordByLengthArray) {
		boolean allOverflowed;
		for (int i,j=indexes.length-1;j>=0;j--) {
			i = wordLengthCounts[j];
			
			//go backwards and increment all indexes
			while (--i>=0 && ++indexes[j][i]>=wordByLengthArray[wordLengths[j]].length);
			allOverflowed = (i<0); 
			
			//fix overflows
			while (++i<wordLengthCounts[j]) {
				indexes[j][i] = (i>0? indexes[j][i-1]:0);
			}
			
			if (!allOverflowed) {
				return true;
			}
		}
		//if everything overflowed, then we have reached the end of all indexes.
		return false;
	}
	
	//gets sentence by word indexes
	private static String BuildWords(int[] wordLengthCounts, int[][] indexes, int[] wordLengths, String[][] words, StringBuilder builder, String seperator) {
		//create word
		for (int i=0;i<wordLengthCounts.length;i++) {
			for(int j=0;j<wordLengthCounts[i];j++) {
				builder.append(words[wordLengths[i]][indexes[i][j]]);
				builder.append(" ");
			}
		}
		String result = builder.toString().substring(0,builder.toString().length()-seperator.length());
		builder.setLength(0);
		return result;
	}
		*/


	
	//gets all unique permutations from a list of single permutations (eg. all unique anagrams/anagrams partial to word order from a list of anagrams impartial to word order)
	//we do list of matches so hashset actually makes sense (since Θ(1) insert)
	//this is just Heap's algorithm to keep stuff dynamic (which was the initial goal)
	/*public static void GetPermutationsOfMatch(HashSet<String> matches) {
		int i;
		String[] MATCHES = new String[matches.size()];
		var joiner = new StringJoiner(" ");
		matches.toArray(MATCHES);
		for (String match: MATCHES) {
			String[] words = match.split(" ");
		
			//get all permutations of combinations of words
			int[] indexes = new int[words.length];
			i=0;
			while (i<words.length) {
				if (indexes[i] < i) {
					Main.Swap(words, i % 2 == 0 ?  0: indexes[i], i);
					//add permutation
					for(var word : words) {
						joiner.add(word);
					}
					matches.add(joiner.toString());
					
					indexes[i]++;
					i=0;
				}
				else {
					indexes[i] = 0;
					i++;
				}
			}
		}
    }*/
	
	public static void GetPermutationsOfMatch(HashSet<String> matches) {
		String[] MATCHES = new String[matches.size()];
		matches.toArray(MATCHES);
		ExecutorService executor = Executors.newFixedThreadPool(Main.threads);
		var results = new ArrayList<Future<HashSet<String>>>();
		
		for (int t=0;t<Main.threads;t++) {
			int thread = t;
			var runner = new Callable<HashSet<String>>() {
				public HashSet<String> call() {
					var permutations = new HashSet<String>();
					for (int j=thread; j<MATCHES.length; j+= Main.threads) {
						var match = MATCHES[j];
						String[] words = match.split(" ");
			
						//get all permutations of combinations of words
						int[] indexes = new int[words.length];
						int i=0;
						while (i<words.length) {
							if (indexes[i] < i) {
								Main.Swap(words, i % 2 == 0 ?  0: indexes[i], i);
								//add permutation
								permutations.add(String.join(" ",words));
								
								indexes[i]++;
								i=0;
							}
							else {
								indexes[i] = 0;
								i++;
							}
						}
					}
					return permutations;	
				}
			};
			results.add(executor.submit(runner));
		}
		
		//await threads termination
		executor.shutdown();
		try {
			executor.awaitTermination(99999, TimeUnit.SECONDS);
		} catch (Exception e) {}
		
		//add new permutations
		for(var result : results) {
			try {
				matches.addAll(result.get());
			} catch (Exception e) {}
		}
    }
}
