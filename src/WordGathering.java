import java.io.BufferedReader;
import java.io.FileReader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;

public class WordGathering {
    public static int[] primes;
    public static int[] anagramCharList;
    public static long anagramFactorization;

    public static String[] Perform() {
        //setup
        anagramCharList = anagramToCharacterCount(Main.anagramString.replaceAll("\\s+",""));
        primes = GetPrimes();
        anagramFactorization = GetFactorization(anagramCharList);
		System.out.println(anagramFactorization); 
        
        //gathering
        return ReadWordFile();

    }

    //gets the primes used to check anagrams by factorization
    private static int[] GetPrimes() {
        //get primes
		ArrayList<Integer> prime = new ArrayList<Integer>();
		for(int i=2 ; prime.size()<anagramCharList.length ; i++) if(isPrime(i)) prime.add(i);
		
		//sort primes by frequency in anagram to prevent overflow when factorizing (for matches)
		class primeFrequencySorter{
			public int index;
			public int value;
			public primeFrequencySorter(int a, int b) {index=a;value=b;}
		}
		ArrayList<primeFrequencySorter> sorter = new ArrayList<primeFrequencySorter>();
		for (int i=0;i<prime.size();i++) sorter.add(new primeFrequencySorter(i,anagramCharList[i]));
		class thisCompare implements Comparator<primeFrequencySorter>{
			public int compare(primeFrequencySorter i, primeFrequencySorter j) {
				return j.value-i.value;
		}}
		sorter.sort(new thisCompare());
		var primes = new int[prime.size()];
		for (int i=0;i<prime.size();i++) primes[sorter.get(i).index]=prime.get(i);
        return primes;
    }

    //gets a list of words the message must be comprised of after which a list of preporatory operations are performed
	public static String[] ReadWordFile() {
		//read file
		FileReader fReader;
		try {
			fReader = new FileReader("wordlist.txt");
			BufferedReader bReader = new BufferedReader(fReader);
			String word;
			var words = new HashSet<String>();
			
			//get possible words
			while((word = bReader.readLine()) != null) {
				//check if the word contains more of a letter than is possible in the anagram
				if (LettersAvailable(word)) {
					//handle single letter edge cases 
					if (word.length()>1 || word.matches("[aoi]")) words.add(word);
				}
			}
			bReader.close();
			fReader.close();
            var arr = new String[words.size()];
			words.toArray(arr);
            return arr;
		} catch (Exception e) {
			e.printStackTrace();
			return null;
		}
	}

    public static HashMap<Integer,String[]> FilterWordsByLength(String[] words) {
        //get hashmap of words by length (eg. 5 -> all 5 letter words)
        var wordsByLength = new HashMap<Integer,ArrayList<String>>();
        for(var word : words) {
            //add word to list of same letter count words
            if (wordsByLength.containsKey(word.length())) { 
                var wordList = wordsByLength.get(word.length());
                wordList.add(word);;
            }
            //create new list if it does not exist for that letter count
            else wordsByLength.put(word.length(),new ArrayList<String>()); 
        }

        //convert arraylists to string
        var result = new HashMap<Integer,String[]>();
        for(var length : wordsByLength.keySet()) {
            var temp = new String[wordsByLength.get(length).size()];
            wordsByLength.get(length).toArray(temp);
            result.put(length,temp);
        }
        return result;
    }

    public static String[][] ConvertWordMappingToArray(HashMap<Integer,String[]> map) {
        //reformat hashmap to use arrays instead of arraylist
        int longestLength = 0;
        for(int length : map.keySet()) longestLength = Math.max(longestLength,length);
        
        //+1 to make 1-indexed
        var wordByLengthArray = new String[longestLength+1][];
        for(int j=1;j<=longestLength;j++) {
            wordByLengthArray[j] = map.get(j);
        }

        return wordByLengthArray;
    }

    //gets the corresponding factorizations to each word in the word list
    public static long[][] CalculateFactorizations(String[][] wordsByLength) {
        long[][] factorizations = new long[wordsByLength.length][];
        for (int i=0 ; i<wordsByLength.length ; i++) {
            if(wordsByLength[i]==null) wordsByLength[i] = new String[0];
            factorizations[i] = new long[wordsByLength[i].length];
            for(int j=0 ; j<wordsByLength[i].length; j++) {
                factorizations[i][j] = GetFactorization(anagramToCharacterCount(wordsByLength[i][j]));
            }
        }
        return factorizations;
    }

    //sorts the given arrays by the factorization
    public static void SortByFactorizations(String[] words, long[] factorizations) {
        //custom sorter to remember index
        class factorizationSorter{
			public String word;
			public long value;
			public factorizationSorter(String a, long b) {word=a;value=b;}
		}
        var sorterArray = new factorizationSorter[factorizations.length];
        for(int i=0; i<factorizations.length; i++) {
            sorterArray[i] = new factorizationSorter(words[i], factorizations[i]);
        }
        class thisCompare implements Comparator<factorizationSorter>{
                public int compare(factorizationSorter i, factorizationSorter j) {
                    return Long.compare(i.value,j.value);
            }
        }
        Arrays.sort(sorterArray, new thisCompare());

        //map original arrays to new values
        for(int i=0; i<sorterArray.length; i++) {
            words[i] = sorterArray[i].word;
            factorizations[i] = sorterArray[i].value;
        }
    }

    public static int[] GetWordLengths(HashMap<Integer,String[]> wordMapping) {
        var result = new int[wordMapping.keySet().size()];
        int i = 0;
        for(int length : wordMapping.keySet()) {
            result[i] = length;
            i++;
        }
        Arrays.sort(result);

        //reverse to make from highest to lowest
        for(i=0;i<result.length/2;i++) {
            Main.Swap(result,i,result.length-1-i);
        }
        return result;
    }

    //converts a string to a list of character frequencies
	public static int[] anagramToCharacterCount(String anagram) {
		int[] charCount = new int[26];
		
		//get count of all characters
		for(int i=0;i<anagram.length();i++) {
			char c = anagram.charAt(i);
			charCount[c-'a']++;
		}
		return charCount;
	}
	
	//checks if a number is prime
	public static boolean isPrime(int n) {
		for (int i=2;i<Math.sqrt(n);i++) {
			if (n%i==0) return false;
		}
		return true;
	}
	
	//gets prime factorization according to how many of each prime number exists
	public static long GetFactorization(int[] primeCounts) {
		long result = 1;
		for (int i=0;i<primeCounts.length;i++) for (int j=0;j<primeCounts[i];j++) result*=primes[i];
		return result;
	}

    //checks if the given string contains more of any one letter than appears in the anagram
	private static int[] charList;
	private static boolean LettersAvailable(String word) {
		charList = new int[26];
		for (int i=0;i<word.length();i++) {
			//get char index in alphabet
			int charIndex = word.charAt(i)-'a';
			
			//if char is not in alphabet
			if (charIndex<0 || charIndex>=anagramCharList.length ||

			//or if the count of a letter is greather than the anagram letter count then the word cannot be part of the anagram.
				++charList[charIndex]>anagramCharList[charIndex]) return false;
		}
		return true;
	}
}
