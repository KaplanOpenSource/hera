import { useCallback } from 'react';
import { useNavigate } from 'react-router-dom';
import { useProjectStore } from '../stores/useProjectStore';
import { useShowDocumentStore } from '../stores/useShowDocumentStore';
import { projectPath } from './projectPath';

// Gives a call that shows a document in its tab, in the same browser tab, with no page load.
export const useShowDocument = () => {
  const navigate = useNavigate();
  const projectName = useProjectStore(state => state.currProjectName);
  const showDocument = useShowDocumentStore(state => state.showDocument);

  return useCallback((docOid: string) => {
    const newPath = projectPath(projectName, docOid);
    if (location.pathname !== newPath) {
      navigate(newPath, { replace: true });
    }
    showDocument(docOid);
  }, [navigate, projectName, showDocument]);
};
