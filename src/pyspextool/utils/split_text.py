import copy

def split_text(
        text:str, 
        length:int=68):

    """
    To split text into lines of a given (i.e., not longer than) length.


    Input Parameters
    ----------------
    text : str
        The text to be split.

    length : int, optional, default=68
        The requested length of each line.

    Returns
    -------
    list of str
         A list of str where element's length is <=`length`.

    Examples
    --------
    > str = 'This flat was created by combining twenty images.'
    > splittext(str,length=10)
      ['This flat was ', 'created by ', 'combining twenty ', 'images.']

    """

    if isinstance(text,list):
        mtext = ''
        for t in text: mtext+=t
        text = copy.deepcopy(mtext)

    ntext = text

    if len(text) <= length:
        return text

    arr = []

    while len(ntext) > length:

        # Cannot cut at less than the length of a word
        
        i = 0        
        pos = -1
        while pos == -1:

            pos = ntext.rfind(' ', 0, length-1+i)
            i += 1
            
        left, ntext = ntext[:pos+1], ntext[pos+1:]        
        arr.append(left)

    arr.append(ntext)

    return arr
